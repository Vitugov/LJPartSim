#pragma once

#include <memory>
#include <vector>
#include <cuda_runtime.h>
#include "data_set/structures/spawn_buffer.h"          // data_set::SpawnBufferStorage / SpawnBuffer
#include "domains/content/content_removals.h"          // S3: pending-rect runtime
#include "shared_structures.h"     // core::shared::SpawnMoleculeRequest / SpawnResult
#include "gcore/d_array.h"


// Forward declaration (pointer member only)
namespace igw { class InfiniteGpuWorld; }
namespace particle_craft::core::log { class GpuLogSession; }


namespace particle_craft::domains_management::content
{
	// Top-level interface for molecule CONTENT edits (spawn / remove) on the active domain
	// set. Owns the spawn staging buffer; resolves world->domain via the igw world facade;
	// launches the content kernels (domains_management::content). DomainSetController is its
	// single client and delegates here (single-writer of domain content preserved).
	//
	// D1b: called from the OWNER thread between ticks (commands drained from the inbox).
	// No per-op device sync — the kernels are FIFO-ordered on the blocking sim stream
	// before the next tick; the spawn upload is a synchronous H2D (staging reuse safe).
	class DomainContentEditor {
	public:
		// open_boundary: generalSettings.openBoundary != 0 — no frozen skin, so
		// the host-side spawn skin filter and the remove kernel's skin guard are off.
		// gpu_log: the diagnostics session — the spawn kernel carries a descriptor
		// for the BOND_BIRTH_HOT tripwire (Ф′3; the liq₈ lazy birth rule).
		// bond_catalog_off: the [Domain | BondCatalog?] content-section offset
		// (0 = bonds disabled) — the editor's accessors must carry it so the
		// spawn kernel can stamp birth tags (solid authoring S1).
		// type_site_counts: LJ sites per molecule type (S2 row spans).
		DomainContentEditor(igw::InfiniteGpuWorld* world, int molecule_types_count,
		                    cudaStream_t sim_stream, bool open_boundary,
		                    std::shared_ptr<core::log::GpuLogSession> gpu_log,
		                    uint32_t bond_catalog_off,
		                    std::vector<uint8_t> type_site_counts);
		~DomainContentEditor();

		DomainContentEditor(const DomainContentEditor&) = delete;
		DomainContentEditor& operator=(const DomainContentEditor&) = delete;

		// Validate + resolve + place molecules into `layer` (0 = front, 1 = back;
		// D3). Returns the count of valid requests; fills results[] per request
		// (status 0 OK / 1 out_of_bounds / 3 invalid_type). The layer is already
		// validated at the API surface — it only selects the target accessor.
		// tracked_id (mech twin spawn only): stamped into the tracked_id column
		// of EVERY molecule of this batch; 0 = not tracked (all other callers).
		// bonds/bond_count (S2, API-validated): birth bonds of the batch. A
		// bonded batch is ATOMIC (any per-molecule reject or device-capacity
		// pre-flight failure refuses the WHOLE batch, loud log, return 0) and
		// born MATURE.
		int spawn_molecules(int layer, const core::shared::SpawnMoleculeRequest* requests, int count,
		                   core::shared::SpawnResult* results, uint16_t tracked_id = 0,
		                   const core::shared::SpawnBondRequest* bonds = nullptr, int bond_count = 0);

		// Remove all molecules inside the world-space rectangle on `layer`.
		// S3 (the unified death channel): enqueues a pending rect — the WSM's
		// Settle hook consumes it at the NEXT update's prep (leave_flags +
		// obituaries; the consolidation scatter carries the catalog). Returns
		// 1 on enqueue, 0 on overflow of the per-update rect budget (loud).
		int remove_molecules(int layer, double x1, double y1, double x2, double y2);

		// S3: the WSM-facing runtime (stable pointer; wired once).
		ContentRemovalsRuntime* removals_runtime() { return &m_removals; }

	private:
		igw::InfiniteGpuWorld*                        m_world;
		int                                           m_molecule_types_count;
		cudaStream_t                                  m_sim_stream;
		bool                                          m_open_boundary;
		uint32_t                                      m_bond_catalog_off;
		std::vector<uint8_t>                          m_type_site_counts;
		std::shared_ptr<core::log::GpuLogSession>     m_gpu_log;
		std::unique_ptr<data_set::SpawnBufferStorage> m_spawn_storage;
		// (active slot, adds) list for the deterministic spawn count pass.
		gcore::d_array<int2>                          m_adds_staging;
		// S2 bonded-batch staging: half-records, per-entry batch row totals,
		// per-entry pre-flight {ok, tail}.
		gcore::d_array<data_set::SpawnBondRecord>     m_bond_rec_staging;
		gcore::d_array<int>                           m_batch_rows_staging;
		gcore::d_array<int2>                          m_preflight_staging;
		// S3: per-layer pending removal rects (device) + the WSM runtime.
		gcore::d_array<double4_16a>                   m_remove_rects[2];
		ContentRemovalsRuntime                        m_removals{};
	};
}
