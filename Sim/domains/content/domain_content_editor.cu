#include "domains/content/domain_content_editor.h"
#include "domains/active_domains_bridge.h"
#include "data_set/structures/current_domains_data.h"
#include "core/domain_offset.h"
#include "core/common/global_position.h"
#include "domains/content/spawn_molecules_kernel.cuh"      // content::spawn_molecules_kernel
#include "physics/bond/bond_birth_tag.cuh"                 // S1: host-side spawn tag
#include "physics/molecules/lambda_state.h"                // λ-tick latch
// (S3: the swap-with-last remove kernel is gone — removals ride the unified
// death channel via pending rects; see content_removals.h / remove_rects_operation.cuh.)
#include "core/log/gpu_log_session.h"                      // BOND_BIRTH_HOT tripwire descriptor
#include "gcore/cuda_error_check.h"
#include "gcore/log_macro.h"
#include <algorithm>
#include <vector>
#include <cstdint>
#include <unordered_map>


namespace particle_craft::domains_management::content
{
	using core::common::GlobalPosition;
	using data_set::CurrentDomainsData;
	using igw::DomainOffsets;
	using core::shared::SpawnMoleculeRequest;
	using core::shared::SpawnResult;

	DomainContentEditor::DomainContentEditor(igw::InfiniteGpuWorld* world, int molecule_types_count,
	                                         cudaStream_t sim_stream, bool open_boundary,
	                                         std::shared_ptr<core::log::GpuLogSession> gpu_log,
	                                         uint32_t bond_catalog_off,
	                                         std::vector<uint8_t> type_site_counts)
		: m_world(world)
		, m_molecule_types_count(molecule_types_count)
		, m_sim_stream(sim_stream)
		, m_open_boundary(open_boundary)
		, m_bond_catalog_off(bond_catalog_off)
		, m_type_site_counts(std::move(type_site_counts))
		, m_gpu_log(std::move(gpu_log))
		, m_spawn_storage(std::make_unique<data_set::SpawnBufferStorage>())
	{
	}

	DomainContentEditor::~DomainContentEditor() = default;

	int DomainContentEditor::spawn_molecules(int layer, const SpawnMoleculeRequest* requests, int count, SpawnResult* results, uint16_t tracked_id,
	                                         const core::shared::SpawnBondRequest* bonds, int bond_count)
	{
		if (m_world == nullptr) return 0;
		if (count <= 0 || count > data_set::SpawnBuffer::CAPACITY) return 0;
		// S2: a bonded batch needs a bond world (the API cannot see the world
		// mode — this is the owner-side leg of the reject).
		const bool bonded = bonds != nullptr && bond_count > 0;
		if (bonded && m_bond_catalog_off == 0) {
			LOG_ERROR("spawn_molecules: bonded batch in a non-bond world — refused");
			return 0;
		}

		// First pass: CPU validation into a LOCAL staging vector. The SoA
		// buffer layout depends on the element count, so writing into a
		// max-count layout and then re-preparing for valid_count shifted
		// every array except the first — a latent bug that fired as soon as
		// a batch contained rejected requests (garbage types/positions).
		struct PendingSpawn {
			int domain_idx;
			int2 dpos;             // domain WORLD grid position (spawn tag input)
			float lx, ly, vx, vy, orientation, ang_vel;
			uint16_t type;
			uint16_t tracked_id;   // pair id (mech twin spawn); 0 = not tracked
		};
		std::vector<PendingSpawn> pending;
		pending.reserve(count);
		int valid_count = 0;

		// Mapping valid_index -> original_index (to write results back).
		std::vector<int> valid_to_original(count);

		// First host-side reject, kept for the diagnostic below: a bonded batch
		// dies whole and the API statuses were already returned optimistically,
		// so this log line is the ONLY trace the author ever gets — it must name
		// the offending point, not just a count.
		int first_bad = -1;
		const char* first_why = nullptr;

		for (int i = 0; i < count; ++i) {
			const auto& req = requests[i];

			// Validate the molecule type.
			if (req.moleculeTypeId < 0 || req.moleculeTypeId >= m_molecule_types_count) {
				results[i].status = core::shared::SPAWN_INVALID_TYPE;
				continue;
			}

			// World coordinates -> domain + local position; resolve against the active set.
			const GlobalPosition pos(make_double2(req.worldX, req.worldY));
			const int domain_idx = m_world->domain_index(pos.domainPosition, 0); // world 0 = THE world (single-world contract, see igw add_world)
			if (domain_idx < 0) {
				results[i].status = core::shared::SPAWN_OUT_OF_BOUNDS;
				if (first_bad < 0) { first_bad = i; first_why = "outside the active set"; }
				continue;
			}

			// Frozen-skin rejection (7b), HOST-SIDE: the deterministic slot
			// scheme reserves count+ordinal slots up front — a GPU-side drop
			// would leave a zero-initialized phantom molecule. Same predicate
			// as physics_engine::frozen_skin, evaluated against the active set
			// this batch's kernels run on (one owner iteration, no rebuild
			// in between). Also upgrades the old silent drop to an honest
			// out-of-bounds status. Open-boundary mode has no skin — no rejection.
			if (!m_open_boundary) {
				namespace domains_cfg = core::config::domains;
				const bool open_w = m_world->domain_index(
					make_int2(pos.domainPosition.x - 1, pos.domainPosition.y), 0) < 0;
				const bool open_e = m_world->domain_index(
					make_int2(pos.domainPosition.x + 1, pos.domainPosition.y), 0) < 0;
				const bool open_s = m_world->domain_index(
					make_int2(pos.domainPosition.x, pos.domainPosition.y - 1), 0) < 0;
				const bool open_n = m_world->domain_index(
					make_int2(pos.domainPosition.x, pos.domainPosition.y + 1), 0) < 0;
				if (open_w || open_e || open_s || open_n) {
					const double chunk_w = domains_cfg::WIDTH / 6.0;
					const double chunk_h = domains_cfg::HEIGHT / 6.0;
					const int cx = static_cast<int>(pos.localPosition.x / chunk_w);
					const int cy = static_cast<int>(pos.localPosition.y / chunk_h);
					const int lo = domains_cfg::FROZEN_SKIN_CHUNKS - 1;
					const int hi_x = 6 - domains_cfg::FROZEN_SKIN_CHUNKS;
					const int hi_y = 6 - domains_cfg::FROZEN_SKIN_CHUNKS;
					if ((open_w && cx <= lo) || (open_e && cx >= hi_x) ||
					    (open_s && cy <= lo) || (open_n && cy >= hi_y)) {
						results[i].status = core::shared::SPAWN_OUT_OF_BOUNDS;
						if (first_bad < 0) {
							first_bad = i;
							first_why = "in the FROZEN SKIN of a boundary domain "
								"(the outer 3 chunks = 37.5 A per open edge are pinned)";
						}
						continue;
					}
				}
			}

			pending.push_back(PendingSpawn{
				domain_idx,
				make_int2(pos.domainPosition.x, pos.domainPosition.y),
				static_cast<float>(pos.localPosition.x),
				static_cast<float>(pos.localPosition.y),
				req.velocityX, req.velocityY,
				req.orientation, req.angularVelocity,
				static_cast<uint16_t>(req.moleculeTypeId),
				tracked_id });
			valid_to_original[valid_count] = i;
			valid_count++;
		}

		if (valid_count == 0) return 0;
		// S2 ATOMICITY: a bonded batch must place EVERY molecule — a partial
		// placement would leave dangling half-records. Any host-side reject
		// (OOB / frozen skin) above refuses the whole batch. Note: with
		// valid_count == count, the batch index of a bond EQUALS the staging
		// index v (nothing was filtered).
		if (bonded && valid_count != count) {
			LOG_ERROR("spawn_molecules: bonded batch refused — {} of {} molecules "
				"rejected host-side; the batch is atomic. First offender: request #{} "
				"at world ({:.2f}, {:.2f}) — {}. Move the body into the skin-free part "
				"of the active set (or grow the active zone); the batch's own SIZE is "
				"not a limit.",
				count - valid_count, count, first_bad,
				(first_bad >= 0) ? requests[first_bad].worldX : 0.0,
				(first_bad >= 0) ? requests[first_bad].worldY : 0.0,
				(first_why != nullptr) ? first_why : "unknown");
			return 0;
		}

		// Single layout build for the FINAL count, then fill + upload.
		// Deterministic slots (F13-R9): per-domain ordinals in request order +
		// the per-domain add list for the count-update pass.
		m_spawn_storage->prepare(valid_count);
		auto& buf = m_spawn_storage->host_buffer;
		std::unordered_map<int, int> domain_adds;
		std::unordered_map<int, int> domain_rows;   // S2: batch row totals per domain
		for (int v = 0; v < valid_count; ++v) {
			const PendingSpawn& p = pending[v];
			const int ord = domain_adds[p.domain_idx]++;
			buf.domain_index[v]    = p.domain_idx;
			buf.ordinal[v]         = ord;
			buf.localX[v]          = p.lx;
			buf.localY[v]          = p.ly;
			buf.velocityX[v]       = p.vx;
			buf.velocityY[v]       = p.vy;
			buf.orientation[v]     = p.orientation;
			buf.angularVelocity[v] = p.ang_vel;
			buf.moleculeTypeId[v]  = p.type;
			buf.trackedId[v]       = p.tracked_id;
			// S1: the birth tag — a pure function of the birth facts, computed
			// host-side (S2 needs tags known before rows are written). The
			// kernel writes it to the catalog only in bond worlds.
			buf.bondTag[v] = physics_engine::bond::spawn_birth_tag(
				physics_engine::bond::float_bits(p.lx),
				physics_engine::bond::float_bits(p.ly),
				p.dpos, ord, layer);
			// S2: row allocation — a per-domain prefix over the batch in
			// ordinal order (deterministic); zero planes for plain batches.
			if (bonded) {
				const int sites = (p.type < m_type_site_counts.size())
					? m_type_site_counts[p.type] : 1;
				buf.bondRowOffset[v] = static_cast<uint16_t>(domain_rows[p.domain_idx]);
				buf.bondSiteCount[v] = static_cast<uint8_t>(sites);
				domain_rows[p.domain_idx] += sites;
			} else {
				buf.bondRowOffset[v] = 0;
				buf.bondSiteCount[v] = 0;
			}
		}
		m_spawn_storage->upload();

		// S2: build both catalog halves per bond (partner tags are known now),
		// sorted by (v, site, partner_tag) — the canonical row order the bond
		// kernel writes verbatim.
		std::vector<data_set::SpawnBondRecord> records;
		if (bonded) {
			records.reserve(static_cast<size_t>(bond_count) * 2);
			for (int k = 0; k < bond_count; ++k) {
				const auto& b = bonds[k];
				records.push_back(data_set::SpawnBondRecord{
					buf.bondTag[b.moleculeIndexB],
					static_cast<uint16_t>(b.moleculeIndexA),
					static_cast<uint8_t>(b.siteOrdinalA),
					static_cast<uint8_t>(b.siteOrdinalB) });
				records.push_back(data_set::SpawnBondRecord{
					buf.bondTag[b.moleculeIndexA],
					static_cast<uint16_t>(b.moleculeIndexB),
					static_cast<uint8_t>(b.siteOrdinalB),
					static_cast<uint8_t>(b.siteOrdinalA) });
			}
			std::sort(records.begin(), records.end(),
				[](const data_set::SpawnBondRecord& a, const data_set::SpawnBondRecord& b) {
					if (a.v != b.v) return a.v < b.v;
					if (a.site != b.site) return a.site < b.site;
					return a.partner_tag < b.partner_tag;
				});
		}

		// S1: the accessor must carry the bond-catalog offset — the spawn
		// kernel's tag stamp gates on it (0 = plain world, zero writes).
		const CurrentDomainsData data = data_set::make_current_domains_data(
			m_world->view(), 0, 0, 0, m_bond_catalog_off);
		if (!data.is_valid()) return 0;
		// D3: target accessor selected by layer in one place. A one-layer world
		// has no back plane — the API rejects layer 1 before we get here, but
		// guard anyway (silent no-op rather than a null-deref).
		const data_set::DomainAccessor target = data.layer_accessor(layer);
		if (target.domains == nullptr) return 0;

		// Launch the content kernel (inlined from the former WorldSimulationManager::spawn_molecules).
		// No device sync (D1b): upload() above is a synchronous H2D on the null stream —
		// the host staging is reusable as soon as it returns, and the copy is ordered
		// after any previous spawn kernel on the BLOCKING sim stream. The kernel itself
		// is FIFO-ordered before the next tick on the same stream. Revisit in D2
		// (non-blocking sim stream / async upload would break both assumptions).
		const data_set::SpawnBuffer& spawn_buffer = m_spawn_storage->device_buffer;
		if (spawn_buffer.count > 0 && data.domains_count > 0) {
			constexpr int BLOCK_SIZE = 256;
			const int grid_size = (spawn_buffer.count + BLOCK_SIZE - 1) / BLOCK_SIZE;
			// The tripwire descriptor (Ф′3): tick 0 — owner-side edit between
			// ticks (the energymeter-controller precedent).
			core::log::GpuLogBufferDesc log_desc{};
			if (m_gpu_log) log_desc = m_gpu_log->get_descriptor(0);

			// The per-domain adds list rides EVERY path now (count update; S2
			// pre-flight/bond stamps for bonded batches).
			std::vector<int2> adds;
			adds.reserve(domain_adds.size());
			for (const auto& [dom, n] : domain_adds) {
				adds.push_back(make_int2(dom, n));
			}
			const int entries = static_cast<int>(adds.size());
			if (m_adds_staging.size() < adds.size()) {
				m_adds_staging.allocate(adds.size());
			}
			CHECK_CUDA_ERROR(cudaMemcpy(m_adds_staging.data(), adds.data(),
				adds.size() * sizeof(int2), cudaMemcpyHostToDevice));

			if (bonded) {
				// S2 pre-flight: the device-only capacities (molecule pool +
				// bond-row space). A synchronous readback on the owner thread —
				// a cold path by design; any failure refuses the WHOLE batch
				// BEFORE anything is written (atomicity).
				std::vector<int> batch_rows(entries, 0);
				for (int e = 0; e < entries; ++e) {
					const auto it = domain_rows.find(adds[e].x);
					batch_rows[e] = (it != domain_rows.end()) ? it->second : 0;
				}
				if (m_batch_rows_staging.size() < static_cast<size_t>(entries))
					m_batch_rows_staging.allocate(entries);
				if (m_preflight_staging.size() < static_cast<size_t>(entries))
					m_preflight_staging.allocate(entries);
				if (m_bond_rec_staging.size() < records.size())
					m_bond_rec_staging.allocate(records.size());
				CHECK_CUDA_ERROR(cudaMemcpy(m_batch_rows_staging.data(), batch_rows.data(),
					entries * sizeof(int), cudaMemcpyHostToDevice));
				CHECK_CUDA_ERROR(cudaMemcpy(m_bond_rec_staging.data(), records.data(),
					records.size() * sizeof(data_set::SpawnBondRecord), cudaMemcpyHostToDevice));
				spawn_bond_preflight_kernel<<<entries, BLOCK_SIZE, 0, m_sim_stream>>>(
					m_adds_staging.data(), m_batch_rows_staging.data(), entries,
					target, data.domains_count, m_preflight_staging.data());
				CHECK_CUDA_ERROR(cudaGetLastError());
				std::vector<int2> flags(entries);
				CHECK_CUDA_ERROR(cudaMemcpyAsync(flags.data(), m_preflight_staging.data(),
					entries * sizeof(int2), cudaMemcpyDeviceToHost, m_sim_stream));
				CHECK_CUDA_ERROR(cudaStreamSynchronize(m_sim_stream));
				for (int e = 0; e < entries; ++e) {
					if (flags[e].x == 0) {
						LOG_ERROR("spawn_molecules: bonded batch refused — domain slot {} "
							"fails the capacity pre-flight (pool or bond rows); the batch is atomic",
							adds[e].x);
						return 0;
					}
				}
			}

			spawn_molecules_kernel<<<grid_size, BLOCK_SIZE, 0, m_sim_stream>>>(
				spawn_buffer, target, data.neighbors, data.domains_count, log_desc,
				bonded ? 1 : 0);
			CHECK_CUDA_ERROR(cudaGetLastError());

			if (bonded) {
				// S2: stamp the OLD-layout rows/mappings (before the count
				// update — the slot formula is count + ordinal, as in the
				// spawn kernel).
				spawn_bonds_kernel<<<entries, 32, 0, m_sim_stream>>>(
					spawn_buffer, m_bond_rec_staging.data(),
					static_cast<int>(records.size()),
					m_adds_staging.data(), m_preflight_staging.data(), entries,
					target, data.domains_count);
				CHECK_CUDA_ERROR(cudaGetLastError());
			}

			// Count-update pass (deterministic spawn): advance each touched
			// domain's count by its batch size, clamped to the limit.
			const int add_blocks = (entries + BLOCK_SIZE - 1) / BLOCK_SIZE;
			spawn_count_update_kernel<<<add_blocks, BLOCK_SIZE, 0, m_sim_stream>>>(
				m_adds_staging.data(), entries, target, data.domains_count);
			CHECK_CUDA_ERROR(cudaGetLastError());

			// λ-lifecycle: spawns start at intro-λ — latch the per-update
			// λ-tick launch on (one-way for the instance lifetime). Bonded
			// batches are born MATURE and need no ramp.
			if (!bonded) {
				physics_engine::lambda_state::ramp_possible.store(true, std::memory_order_relaxed);
			}
		}

		// Mark the valid requests as successful.
		for (int v = 0; v < valid_count; ++v) {
			results[valid_to_original[v]].status = core::shared::SPAWN_OK;
		}
		return valid_count;
	}

	int DomainContentEditor::remove_molecules(int layer, double x1, double y1, double x2, double y2)
	{
		// S3 (the unified death channel): the removal is a PENDING RECT the
		// WSM's Settle hook consumes at the next update's prep — leave_flags
		// + obituaries there, the consolidation scatter carries the catalog.
		// The old owner-thread swap-with-last kernel is GONE (it was
		// bond-blind: catalog desync + eternal zombie half-records).
		if (m_world == nullptr) return 0;
		const int L = (layer == 1) ? 1 : 0;
		if (m_remove_rects[L].size() == 0) {
			m_remove_rects[L].allocate(ContentRemovalsRuntime::CAPACITY);
			m_removals.rects[L] = m_remove_rects[L].data();
		}
		const int at = m_removals.pending[L];
		if (at >= ContentRemovalsRuntime::CAPACITY) {
			LOG_ERROR("remove_molecules: pending-rect budget exceeded "
				"({} per update) — rect refused", ContentRemovalsRuntime::CAPACITY);
			return 0;
		}
		const double4_16a rect = make_double4_16a(
			std::min(x1, x2), std::min(y1, y2), std::max(x1, x2), std::max(y1, y2));
		CHECK_CUDA_ERROR(cudaMemcpy(
			const_cast<double4_16a*>(m_removals.rects[L]) + at, &rect,
			sizeof(double4_16a), cudaMemcpyHostToDevice));
		m_removals.pending[L] = at + 1;
		return 1;
	}
}
