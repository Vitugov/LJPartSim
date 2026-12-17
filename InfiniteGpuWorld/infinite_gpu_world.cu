#include "infinite_gpu_world.h"
#include "gcore/log_macro.h"
#include <algorithm>


namespace igw
{
	// Extract (and remove) the entries of one world from a pending list.
	static std::vector<int2> take_world_positions(std::vector<UniPos>& pending, int world_index)
	{
		std::vector<int2> out;
		size_t keep = 0;
		for (size_t i = 0; i < pending.size(); ++i) {
			if (pending[i].world_id == world_index) {
				out.push_back(pending[i].position);
			} else {
				pending[keep++] = pending[i];
			}
		}
		pending.resize(keep);
		return out;
	}

	InfiniteGpuWorld::InfiniteGpuWorld(Config config)
		: m_config(std::move(config))
	{
		if (m_config.error_sink != nullptr) {
			set_error_sink(m_config.error_sink);
		}
		if (!m_config.cache_dir.empty()) {
			m_storage.set_cache_dir(m_config.cache_dir);
		}
	}

	InfiniteGpuWorld::~InfiniteGpuWorld()
	{
		// Drain background work while every component is still alive; the
		// members then tear down in reverse declaration order (storage joins its
		// own threads again defensively, the active tables free their GPU state).
		m_storage.sync();
	}

	// ========================================================================
	// Worlds
	// ========================================================================

	int InfiniteGpuWorld::add_world(WorldDesc desc)
	{
		// Single-world contract (see the header): the multi-world plumbing is
		// fenced off until the switch-time eviction / content-edit routing is
		// actually implemented.
		if (m_active != nullptr) {
			LOG_ERROR("InfiniteGpuWorld::add_world: rejected — one world per instance "
			          "(multi-world is fenced off; see add_world docs)");
			return -1;
		}
		m_active = std::make_unique<active::ActiveDomainsIndex>(
			desc.active_capacity, desc.two_layers, desc.aux_block_size,
			m_config.compute_stream);
		return m_storage.add_world(std::move(desc.provider), desc.content_block_size,
			desc.two_layers, desc.active_capacity, desc.content_version);
	}

	// ========================================================================
	// Frame protocol
	// ========================================================================

	uint64_t InfiniteGpuWorld::request_target(const GridRect& active_rect, int world_index)
	{
		m_pending_rect = active_rect;
		m_pending_world = world_index;
		return m_protocol.on_target();
	}

	bool InfiniteGpuWorld::rebuild_pending() const
	{
		return m_protocol.pending(has_pending_const(m_pending_world));
	}

	bool InfiniteGpuWorld::has_pending_const(int world_index) const
	{
		const auto match = [world_index](const UniPos& u) { return u.world_id == world_index; };
		return std::any_of(m_pending_const_add.begin(), m_pending_const_add.end(), match)
		    || std::any_of(m_pending_const_remove.begin(), m_pending_const_remove.end(), match);
	}

	bool InfiniteGpuWorld::apply_swap()
	{
		// GPU-side ordering: the table upload (and every tick after it) must run
		// after the H2D/init kernels of the LAST load into the add world. The host
		// never blocks here; a fresh/fired event makes the wait a no-op. On the
		// fast path this is the PREVIOUS flight's load (its event instance is
		// captured before the new prefetch thread re-records the event).
		cudaEvent_t load_event = m_storage.load_done_event(m_flight_deltas.add_world_index);
		if (load_event != nullptr) {
			CHECK_CUDA_ERROR(cudaStreamWaitEvent(m_config.compute_stream, load_event, 0));
		}

		// Resolve slots for the added domains (metadata stable: no load thread runs).
		std::vector<DomainPointers> domain_pointers(m_flight_deltas.domains_to_add.size());
		m_storage.get_domain_pointers(
			m_flight_deltas.domains_to_add,
			m_flight_deltas.add_world_index,
			domain_pointers.data());

		// Apply to the active tables (D2: guard-wait, mutate, async upload, guard-record).
		const bool applied = m_active->apply_deltas(m_flight_deltas, domain_pointers.data());
		if (!applied) {
			LOG_ERROR("InfiniteGpuWorld: swap rejected (capacity overflow, degraded mode)");
		}
		return applied;
	}

	// Command::ComputeDeltas — the payload half of starting a rebuild. The
	// calculators are stateful and advance HERE — exactly once per started
	// rebuild; the deltas are then applied (or capacity-dropped) by the swap.
	RebuildProtocol::DeltasReport InfiniteGpuWorld::compute_flight_deltas()
	{
		const GridRect active_rect = m_pending_rect;
		const int world_index = m_pending_world;

		active::DomainsUpdateSet active_deltas = m_active_calc.calculateUpdate(active_rect, world_index);
		const bool had_const = has_pending_const(world_index);
		if (!active_deltas.has_changes && !had_const) {
			return {};   // no changes — the protocol consumes the ticket as a no-op
		}

		GridRect storage_rect = active_rect.expanded(m_config.prefetch_margin);
		active::DomainsUpdateSet storage_deltas = m_storage_calc.calculateUpdate(storage_rect, world_index);

		// Filter constant-active positions out of the ACTIVE deltas only: the target
		// must neither re-add an already-pinned active domain nor remove it. Storage
		// deltas are NOT filtered — storage counts are a refcount, and the target's
		// reference is independent of the constant-active pin (see set_constant_active).
		m_registry.filter_deltas(active_deltas);

		// Fold staged constant-active changes of this world into the rebuild,
		// validated against LIVE state (an earlier flight may have changed it):
		//  - add:    activate only what is not active yet; always pin storage (+1).
		//  - remove: deactivate only what is active AND outside the target rect
		//            (rect-covered domains return to the normal target lifecycle);
		//            always unpin storage (-1).
		{
			const std::vector<int2> const_add = take_world_positions(m_pending_const_add, world_index);
			const std::vector<int2> const_remove = take_world_positions(m_pending_const_remove, world_index);
			for (const int2& p : const_add) {
				if (m_active->get_domain_index(p, world_index) < 0) {
					active_deltas.domains_to_add.push_back(p);
				}
				storage_deltas.domains_to_add.push_back(p);
			}
			for (const int2& p : const_remove) {
				if (m_active->get_domain_index(p, world_index) >= 0 && !active_rect.contains(p)) {
					active_deltas.domains_to_remove.push_back(p);
				}
				storage_deltas.domains_to_remove.push_back(p);
			}
			if (!const_add.empty() || !const_remove.empty()) {
				active_deltas.has_changes = true;
				storage_deltas.has_changes = true;
			}
		}

		m_flight_deltas = std::move(active_deltas);
		m_storage_deltas = std::move(storage_deltas);

		// FAST-PATH probe: every added active domain already has a resident page +
		// slot (the prefetch ring of previous rebuilds). Checked BEFORE any thread
		// launch, so the metadata read is race-free. Teleport / faster-than-margin
		// pan fails the check -> the protocol DEFERS the swap until the load completes.
		RebuildProtocol::DeltasReport report;
		report.has_changes = true;
		report.all_resident = m_storage.all_domains_resident(
			m_flight_deltas.domains_to_add, m_flight_deltas.add_world_index);
		report.storage_changed = m_storage_deltas.has_changes;
		return report;
	}

	uint64_t InfiniteGpuWorld::poll_and_apply()
	{
		// Ход 3: the deferred-rebuild DECISIONS (phases B/C, deferred vs fast vs
		// forced swap, the command ORDER, ticket outcomes) live in the sans-IO
		// RebuildProtocol; this loop only executes its commands. One iteration may
		// chain phase B and phase C (finished flight + pending target — no lag).
		const bool prefetch_done = m_protocol.in_flight()
			&& m_storage.prefetch_done(m_flight_deltas.add_world_index);
		m_protocol.begin(prefetch_done, has_pending_const(m_pending_world));

		for (;;) {
			switch (m_protocol.next()) {
			case RebuildProtocol::Command::JoinLoad:
				m_storage.join_load_thread(m_flight_deltas.add_world_index);
				break;
			case RebuildProtocol::Command::ApplySwap:
				// On a capacity-dropped swap the dropped domains still sit in the
				// active table — the protocol never notifies storage for it
				// (pages stay alive; degraded mode; batch flushed at sync()).
				m_protocol.on_swap_result(apply_swap());
				break;
			case RebuildProtocol::Command::NotifySwapApplied:
				// The swap removed the evicted pages' last references: storage
				// launches the collected eviction batch's save, GPU-ordered after
				// the swap's table-upload guard.
				m_storage.on_swap_applied(
					m_flight_deltas.remove_world_index,
					m_active->sync_guard_event());
				break;
			case RebuildProtocol::Command::ComputeDeltas:
				m_protocol.on_deltas(compute_flight_deltas());
				break;
			case RebuildProtocol::Command::StartStorageUpdate:
				// Storage follows the target in the background: evictions are
				// COLLECTED inside (remove_domains), the load thread launches for
				// new/cached pages.
				m_storage.update_storage(m_storage_deltas);
				break;
			case RebuildProtocol::Command::Done:
			default:
				return m_protocol.applied_ticket();
			}
		}
	}

	// ========================================================================
	// Constant-active zones
	// ========================================================================

	int InfiniteGpuWorld::set_constant_active(const GridRect& rect, int world_index)
	{
		if (m_active == nullptr) return -1;

		// Sanity: a rect larger than the whole active-set capacity cannot succeed,
		// and guards the enumeration below against absurd/overflowing inputs.
		const long long rect_area = static_cast<long long>(rect.width()) * rect.height();
		if (rect_area <= 0 || rect_area > m_active->get_capacity()) {
			LOG_ERROR("InfiniteGpuWorld::set_constant_active: rect covers " +
					  std::to_string(rect_area) + " domains (capacity " +
					  std::to_string(m_active->get_capacity()) + "), rejected");
			return -1;
		}

		// Collect not-yet-marked positions of the rect.
		std::vector<int2> fresh;
		fresh.reserve(static_cast<size_t>(rect_area));
		for (int y = rect.y_min(); y <= rect.y_max(); ++y) {
			for (int x = rect.x_min(); x <= rect.x_max(); ++x) {
				const int2 p = make_int2(x, y);
				if (!m_registry.is_constant_active(UniPos(world_index, p))) {
					fresh.push_back(p);
				}
			}
		}
		if (fresh.empty()) return 0;

		// Advisory capacity pre-check: only not-currently-active domains consume new
		// slots. The authoritative check remains in apply_deltas at swap time.
		int new_active = 0;
		for (const int2& p : fresh) {
			if (m_active->get_domain_index(p, world_index) < 0) ++new_active;
		}
		if (m_active->get_domains_count() + new_active > m_active->get_capacity()) {
			LOG_ERROR("InfiniteGpuWorld::set_constant_active: rect would exceed active-set capacity "
					  "(active=" + std::to_string(m_active->get_domains_count()) +
					  " +new=" + std::to_string(new_active) +
					  " > capacity=" + std::to_string(m_active->get_capacity()) +
					  "), nothing applied");
			return -1;
		}

		m_registry.set_constant_active(
			fresh.data(), static_cast<int>(fresh.size()), world_index, true);
		for (const int2& p : fresh) {
			m_pending_const_add.push_back(UniPos(world_index, p));
		}
		return static_cast<int>(fresh.size());
	}

	int InfiniteGpuWorld::clear_constant_active(const GridRect& rect, int world_index)
	{
		// Iterate the registry, not the rect: the registry is bounded by capacity
		// while the rect can be arbitrarily large.
		std::vector<int2> unmarked;
		for (const int2& p : m_registry.get_positions(world_index)) {
			if (rect.contains(p)) {
				unmarked.push_back(p);
			}
		}
		if (unmarked.empty()) return 0;

		m_registry.set_constant_active(
			unmarked.data(), static_cast<int>(unmarked.size()), world_index, false);
		for (const int2& p : unmarked) {
			m_pending_const_remove.push_back(UniPos(world_index, p));
		}
		return static_cast<int>(unmarked.size());
	}

	int InfiniteGpuWorld::clear_all_constant_active(int world_index)
	{
		std::vector<int2> all = m_registry.get_positions(world_index);
		if (all.empty()) return 0;

		m_registry.set_constant_active(
			all.data(), static_cast<int>(all.size()), world_index, false);
		for (const int2& p : all) {
			m_pending_const_remove.push_back(UniPos(world_index, p));
		}
		return static_cast<int>(all.size());
	}

	// ========================================================================
	// Device surface + queries
	// ========================================================================

	RawActiveView InfiniteGpuWorld::view()
	{
		if (m_active == nullptr) return {};
		RawActiveView v;
		v.back_slots = m_active->get_back_table();
		v.front_slots = m_active->get_front_table();
		v.offsets = m_active->get_domain_offsets_link();
		v.back_aux = m_active->get_back_aux();
		v.front_aux = m_active->get_front_aux();
		v.aux_stride = m_active->get_aux_block_size();
		v.neighbors = m_active->get_neighbors_gpu_link();
		v.count = m_active->get_domains_count();
		return v;
	}

	int InfiniteGpuWorld::domain_index(int2 position, int world_index) const
	{
		return m_active != nullptr ? m_active->get_domain_index(position, world_index) : -1;
	}

	int InfiniteGpuWorld::active_count() const
	{
		return m_active != nullptr ? m_active->get_domains_count() : 0;
	}

	int InfiniteGpuWorld::capacity() const
	{
		return m_active != nullptr ? m_active->get_capacity() : 0;
	}

	// ========================================================================
	// Persistence
	// ========================================================================

	void InfiniteGpuWorld::save_worlds(const std::filesystem::path& save_dir)
	{
		m_storage.save_worlds(save_dir);
	}

	bool InfiniteGpuWorld::load_worlds(const std::filesystem::path& save_dir)
	{
		return m_storage.load_worlds(save_dir);
	}
}
