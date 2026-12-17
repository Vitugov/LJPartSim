#include "storage_controller.h"
#include "gcore/math_utils.h"
#include "domain_slot_layout.h"
#include "gcore/log_macro.h"
#include <filesystem>


namespace igw::storage
{
	using gcore::floor_div;

	StorageController::~StorageController()
	{
		free();
	}

	SpatialPageManager* StorageController::find_world(int world_index)
	{
		auto it = world_pages.find(world_index);
		if (it == world_pages.end()) {
			LOG_ERROR(std::string("StorageController: world_index ") + std::to_string(world_index) + " not found");
			return nullptr;
		}
		return it->second.get();
	}

	// ============================================================================
	// World management
	// ============================================================================

	int StorageController::add_world(std::unique_ptr<DomainContentProvider> provider, size_t domain_block_size, bool has_back, int staging_capacity, uint32_t content_version)
	{
		int world_index = static_cast<int>(world_pages.size());

		// Initialize PageIO when the first world is added
		if (world_index == 0) {
			auto cache_dir = m_cache_dir_override.empty()
				? std::filesystem::current_path() / "cache"
				: m_cache_dir_override;
			DomainSlotLayout layout{ domain_block_size, has_back, content_version };
			size_t buffer_size = static_cast<size_t>(config::PAGE_CAPACITY) * layout.slot_size();
			m_page_io.initialize(cache_dir, buffer_size);
		}

		auto page_manager = std::make_unique<SpatialPageManager>();
		page_manager->initialize(std::move(provider), domain_block_size, &m_page_io, world_index, has_back, staging_capacity, content_version);

		world_pages[world_index] = std::move(page_manager);

		return world_index;
	}

	// ============================================================================
	// Working with domains
	// ============================================================================

	static GridRect translate_rect(const GridRect& domain_rect, int region_size)
	{
		if (domain_rect.is_empty()) return GridRect::empty();
		return GridRect(
			make_int2(floor_div(domain_rect.x_min(), region_size),
			          floor_div(domain_rect.y_min(), region_size)),
			make_int2(floor_div(domain_rect.x_max(), region_size),
			          floor_div(domain_rect.y_max(), region_size)));
	}

	void StorageController::update_storage(const DomainsUpdateSet& deltas)
	{
		static constexpr int RS = config::REGION_SIZE;

		GridRect add_pages = translate_rect(deltas.current_rect, RS);
		GridRect remove_pages = translate_rect(deltas.previous_rect, RS);

		// Remove (from remove_world)
		if (!deltas.domains_to_remove.empty()) {
			find_world(deltas.remove_world_index)->remove_domains(deltas.domains_to_remove, remove_pages);
		}

		// Add (into add_world)
		if (!deltas.domains_to_add.empty()) {
			find_world(deltas.add_world_index)->add_domains(deltas.domains_to_add, add_pages);
		}
	}

	bool StorageController::get_domain_pointers(const std::vector<int2>& positions, int world_index, DomainPointers* out)
	{
		if (positions.empty()) return true;
		SpatialPageManager* pm = find_world(world_index);

		for (size_t i = 0; i < positions.size(); i++) {
			DomainSlot slot = pm->resolve_domain_slot(positions[i]);
			out[i] = DomainPointers(slot.d_back, slot.d_front, slot.d_offsets);
		}
		return true;
	}

	// ============================================================================
	// D3 deferred-rebuild primitives
	// ============================================================================

	bool StorageController::prefetch_done(int world_index)
	{
		SpatialPageManager* pm = find_world(world_index);
		return pm == nullptr || pm->load_done();
	}

	void StorageController::join_load_thread(int world_index)
	{
		if (SpatialPageManager* pm = find_world(world_index)) pm->join_load_thread();
	}

	cudaEvent_t StorageController::load_done_event(int world_index)
	{
		SpatialPageManager* pm = find_world(world_index);
		return pm != nullptr ? pm->load_done_event() : nullptr;
	}

	bool StorageController::all_domains_resident(const std::vector<int2>& positions, int world_index)
	{
		SpatialPageManager* pm = find_world(world_index);
		return pm != nullptr && pm->all_domains_resident(positions);
	}

	void StorageController::on_swap_applied(int world_index, cudaEvent_t table_upload_event)
	{
		if (SpatialPageManager* pm = find_world(world_index)) pm->launch_eviction_save(table_upload_event);
	}

	// ============================================================================
	// Synchronization
	// ============================================================================

	void StorageController::sync()
	{
		for (auto& [idx, pm] : world_pages) {
			pm->sync();
		}
	}

	// ============================================================================
	// World save/load
	// ============================================================================

	void StorageController::save_worlds(const std::filesystem::path& save_dir)
	{
		sync();

		std::vector<PageIO::WorldSaveInput> inputs;
		inputs.reserve(world_pages.size());
		for (auto& [world_index, pm] : world_pages) {
			inputs.push_back(pm->collect_save_input());
		}

		m_page_io.save_worlds_async(inputs, save_dir);
	}

	void StorageController::wait_for_save()
	{
		m_page_io.wait_for_save();
	}

	// ============================================================================
	// World load (from a save folder)
	// ============================================================================

	bool StorageController::load_worlds(const std::filesystem::path& save_dir)
	{
		// Gate vs an in-flight save (it may still be writing INTO save_dir).
		m_page_io.wait_for_save();

		// Loud whole-save validation BEFORE importing anything: an old-format
		// save must fail the load, not silently regenerate its regions from the
		// template on first touch.
		std::vector<PageIO::SaveWorldExpectation> expected;
		expected.reserve(world_pages.size());
		for (auto& [world_index, pm] : world_pages) {
			expected.push_back({ world_index, pm->slot_layout() });
		}
		if (!m_page_io.validate_save(save_dir, expected)) {
			LOG_ERROR("load_worlds: save rejected (format/version mismatch, see errors above): "
				+ save_dir.string());
			return false;
		}

		auto imported = m_page_io.import_save(save_dir);
		for (auto& [world_index, regions] : imported) {
			SpatialPageManager* pm = find_world(world_index);
			if (pm == nullptr) {
				LOG_WARNING("load_worlds: save contains a world with no matching active world; skipping");
				continue;
			}
			pm->seed_cached_regions(regions);
			LOG_MESSAGE(std::string("load_worlds: world ") + std::to_string(world_index)
				+ " seeded with " + std::to_string(regions.size()) + " cached regions");
		}
		return true;
	}

	// ============================================================================
	// Resource management
	// ============================================================================

	void StorageController::free()
	{
		// Order: join the background save first, then destroy the page managers
		// (their threads use m_page_io), then release PageIO itself.
		m_page_io.wait_for_save();
		world_pages.clear();
		m_page_io.shutdown();
	}
}
