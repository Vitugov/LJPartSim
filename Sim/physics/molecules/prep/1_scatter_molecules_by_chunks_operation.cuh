#pragma once

#include <cuda_runtime.h>
#include <cstring>
#include "kernel_launcher/kernel_grid_maps.cuh"
#include "kernel_launcher/kernel_traversals.h"
#include "physics/kernel_data_set.h"
#include "physics/physics_aliases.h"
#include "physics/helpers/chunk_coord_validator.cuh"
#include "physics/helpers/segment_sort.cuh"


namespace particle_craft::physics_engine::molecules::preparation::chunk_sort {

    // ========================================================================
    // Canonical chunk sort (determinism D1, Part A — rank-then-scatter).
    //
    // The pre-D1 kernel drew each survivor's slot with
    // atomicAdd(&working_offsets[chunk]) — the within-chunk order was the
    // thread-scheduling arrival order and differed run to run. Now the atomic
    // draw only RESERVES a slot in a shared (key, old-index) table; the final
    // position is the slot's CANONICAL RANK within its chunk segment (see
    // segment_sort.cuh — each survivor counts the segment elements that
    // precede it under a strict total order over state bits). The layout
    // therefore depends only on the multiset of molecule states. The register
    // staging and the scattered write-back are exactly the pre-D1 pattern —
    // only the target slot computation changed. (The design doc sketched a
    // separate RankMoleculesInChunks op + global dest[] scratch; its §6.2 left
    // the rank placement to the implementer — fused here: zero global scratch,
    // zero extra traffic, no extra launch. A physical in-shared segment SORT
    // was tried first and measured 2-5x over the NCU budget — the serialized
    // compare-exchange phases dominate; ranking is synchronization-free.)
    //
    // Key (k0): the raw bits of the float2 position — the FULL position, 64
    // bits (the design doc sketched pos(32)+vel(32) assuming a quantized
    // position; mol_pos_t is float2, so the whole position fits the key and
    // the tie fallback starts directly at velocity, matching the doc's
    // fallback chain). Equal keys mean bit-identical positions; the fallback
    // compares the remaining state bits (velocity, orientation, angular
    // velocity, type, lambda) and finally the old index — molecules that tie
    // through ALL of that are bit-identical and physically interchangeable
    // (R3), so the old-index tiebreak cannot change the resulting bytes.
    //
    // Capacity (R4): the ML guard fires per reservation as before (log +
    // skip); under (impossible-by-construction) overflow the unwritten table
    // slots carry a sentinel that sorts last and is never staged — the kernel
    // stays memory-safe.
    // ========================================================================

    struct ScatterMoleculesByChunksOperation {
        using Data = KernelDataSet;
        using GridMap = kernel_launcher::PerDomainElementGrid<
            kernel_launcher::StrideTraversal,
            DomOps::Cfg::MOLECULES_LIMIT>;

        static constexpr int BLOCK_SIZE = 512;

        static constexpr int MAX_MOLECULES_PER_THREAD =
            (DomOps::Cfg::MOLECULES_LIMIT + BLOCK_SIZE - 1) / BLOCK_SIZE;

        static constexpr uint16_t INVALID_MEMBER = 0xFFFFu;

        static constexpr size_t DYNAMIC_SHARED_MEMORY_BYTES = 0;
        static constexpr size_t STATIC_SHARED_MEMORY_BYTES =
            DomOps::Cfg::CHUNKS_COUNT * sizeof(int)                      // working_offsets[]
            + DomOps::Cfg::MOLECULES_LIMIT * sizeof(unsigned long long)  // s_key[]
            + DomOps::Cfg::MOLECULES_LIMIT * sizeof(uint16_t);           // s_member[]

        // Raw state bits of a <=4-byte field (the comparator must be a pure
        // function of the BITS, not of float semantics — NaN-safe, total).
        template<typename T>
        __device__ __forceinline__
        static uint32_t state_bits(const T& v) {
            static_assert(sizeof(T) <= 4, "state_bits covers <=32-bit fields");
            uint32_t out = 0;
            memcpy(&out, &v, sizeof(T));
            return out;
        }

        // Tie fallback: full lexicographic state compare of molecules a and b
        // (velocity, orientation, angular velocity, type, lambda), final tie =
        // old index (bit-identical molecules — any order, R3).
        __device__ __forceinline__
        static bool state_less(const data_set::Domain* domain, uint16_t a, uint16_t b) {
            const auto& mol = domain->molecules;
            const uint32_t avx = __float_as_uint(mol.velocity[a].x);
            const uint32_t bvx = __float_as_uint(mol.velocity[b].x);
            if (avx != bvx) return avx < bvx;
            const uint32_t avy = __float_as_uint(mol.velocity[a].y);
            const uint32_t bvy = __float_as_uint(mol.velocity[b].y);
            if (avy != bvy) return avy < bvy;
            const uint32_t ao = state_bits(mol.orientation[a]);
            const uint32_t bo = state_bits(mol.orientation[b]);
            if (ao != bo) return ao < bo;
            const uint32_t aw = state_bits(mol.angular_velocity[a]);
            const uint32_t bw = state_bits(mol.angular_velocity[b]);
            if (aw != bw) return aw < bw;
            // Full raw type word (bit A included) — bit A is a deterministic
            // pure function of (update parity, body state), so the rank stays
            // canonical (docs/tracked_molecules_design.md §2.1).
            if (mol.molecule_type_id[a].raw() != mol.molecule_type_id[b].raw())
                return mol.molecule_type_id[a].raw() < mol.molecule_type_id[b].raw();
            const uint32_t al = state_bits(mol.lambda[a]);
            const uint32_t bl = state_bits(mol.lambda[b]);
            if (al != bl) return al < bl;
            return a < b;
        }

        __device__ __forceinline__
            static void process(const Data& data, const int domains_count)
    	{
            const int domain_idx = GridMap::domain_idx();

            data_set::Domain* domain = data.get_domain(domain_idx);
            if (domain == nullptr) return;

            const data_set::DomainWorkspace* domain_workspace = data.workspaces.workspace(domain_idx);

            __shared__ int working_offsets[DomOps::Cfg::CHUNKS_COUNT];
            __shared__ unsigned long long s_key[DomOps::Cfg::MOLECULES_LIMIT];
            __shared__ uint16_t s_member[DomOps::Cfg::MOLECULES_LIMIT];

            const int thread_idx = GridMap::thread_in_block_idx();
            const int block_size = GridMap::block_size();
            const int particles_count = domain->molecules_count;

            const auto& chunks = domain_workspace->molecules_data.chunks;

            // Initialize working cursors from chunks[] and the (key, member)
            // table to sentinels: an unwritten slot must sort LAST and must
            // never be staged (see the capacity note above).
            for (int i = thread_idx; i < DomOps::Cfg::CHUNKS_COUNT; i += block_size) {
                working_offsets[i] = chunks.chunks[i].start;
            }
            for (int i = thread_idx; i < DomOps::Cfg::MOLECULES_LIMIT; i += block_size) {
                s_key[i] = ~0ull;
                s_member[i] = INVALID_MEMBER;
            }
            __syncthreads();

            const bool* leave_flags =
                domain_workspace->molecules_data.transfer_helper.leave_flags;

            // Register buffer for particle data (loaded BEFORE any write-back,
            // same as pre-D1) + this thread's reservation bookkeeping.
            data_set::Molecules<MAX_MOLECULES_PER_THREAD> reg_mol;
            uint16_t my_slot [MAX_MOLECULES_PER_THREAD];
            uint8_t  my_chunk[MAX_MOLECULES_PER_THREAD];

            for (int i = 0; i < MAX_MOLECULES_PER_THREAD; i++) {
                my_slot[i] = INVALID_MEMBER;
            }

            // Phase 1: per survivor — reserve a table slot (racy WITHIN the
            // chunk segment; the rank below erases that order), record
            // (position key, old index), stage the payload into registers.
            for (int reg_idx = 0; reg_idx < MAX_MOLECULES_PER_THREAD; reg_idx++) {
                const int particle_idx = thread_idx + reg_idx * BLOCK_SIZE;
                if (particle_idx >= particles_count) break;
                if (leave_flags[particle_idx]) continue;

                const float2 pos = domain->molecules.position[particle_idx];
                assert(isfinite(pos.x) && isfinite(pos.y));
                const uint16_t chunk_id = ChunkCoordValidator::define_chunk_index_validated<DomOps::Grid>(
                    pos, core::log::CHUNK_CLAMP_MOL_GRID, data.gpu_log);
                assert(DomOps::Grid::is_valid_chunk_index(chunk_id));

                const int slot = atomicAdd(&working_offsets[chunk_id], 1);

                // Guard against domain capacity overflow: skip the OOB write and log it.
                if (slot >= DomOps::Cfg::MOLECULES_LIMIT) {
                    data.gpu_log.push_fields(core::log::CAP_OVERFLOW_MOL_SCATTER,
                        data.gpu_log.encode_dom(static_cast<uint32_t>(domain_idx)),
                        static_cast<uint32_t>(chunk_id),
                        static_cast<uint32_t>(slot),
                        static_cast<uint32_t>(DomOps::Cfg::MOLECULES_LIMIT));
                    continue;
                }

                s_key[slot] = (static_cast<unsigned long long>(__float_as_uint(pos.x)) << 32)
                            | __float_as_uint(pos.y);
                s_member[slot] = static_cast<uint16_t>(particle_idx);
                my_slot[reg_idx] = static_cast<uint16_t>(slot);
                my_chunk[reg_idx] = static_cast<uint8_t>(chunk_id);

                reg_mol.copy_from(domain->molecules, particle_idx, reg_idx);
            }

            // Thread zero updates the particle count: the histogram phase already
            // published the survivors' total (sum of all chunk lengths).
            if (thread_idx == 0) {
                domain->molecules_count = chunks.total_elements;
            }

            __syncthreads();

            // Phase 2a: canonical rank within the chunk segment = the final
            // slot. Reads only (shared table; domain arrays on the rare full-
            // key tie) — the write-back is fenced off below so the tie
            // fallback can never observe half-written state.
            uint16_t new_position[MAX_MOLECULES_PER_THREAD];
            for (int reg_idx = 0; reg_idx < MAX_MOLECULES_PER_THREAD; reg_idx++) {
                new_position[reg_idx] = INVALID_MEMBER;
                if (my_slot[reg_idx] == INVALID_MEMBER) continue;

                const data_set::Chunk chunk = chunks.chunks[my_chunk[reg_idx]];
                const int seg_start = chunk.start;
                const int seg_len = min(static_cast<int>(chunk.length),
                                        DomOps::Cfg::MOLECULES_LIMIT - seg_start);
                const int me = my_slot[reg_idx] - seg_start;
                const unsigned long long my_key = s_key[my_slot[reg_idx]];
                const uint16_t my_member = s_member[my_slot[reg_idx]];

                const int rank = helpers::segment_rank(seg_len, me,
                    [&](int j, int) {
                        const unsigned long long kj = s_key[seg_start + j];
                        if (kj != my_key) return kj < my_key;
                        const uint16_t mj = s_member[seg_start + j];
                        if (mj == INVALID_MEMBER) return false;   // sentinel sorts last
                        return state_less(domain, mj, my_member);
                    });

                new_position[reg_idx] = static_cast<uint16_t>(seg_start + rank);
            }

            __syncthreads();

            // Phase 2b: write-back exactly as pre-D1 (scattered within the chunk).
            for (int reg_idx = 0; reg_idx < MAX_MOLECULES_PER_THREAD; reg_idx++) {
                if (new_position[reg_idx] == INVALID_MEMBER) continue;
                assert(isfinite(reg_mol.position[reg_idx].x) && isfinite(reg_mol.position[reg_idx].y));
                domain->molecules.copy_from(reg_mol, reg_idx, new_position[reg_idx]);

                // Tracked-table maintenance — a schema-level side effect of the
                // sort (design §3): a molecule carrying a tracked_id publishes
                // its new address into ITS layer's entry array. Unique-index
                // write (one molecule owns one (id, layer) entry) — order-free,
                // deterministic. All ids 0 (mech dormant) → the branch never
                // fires, plain-pipeline bit-exactness intact.
                const data_set::tracked_id_t tid = reg_mol.tracked_id[reg_idx];
                if (tid != 0 && data.tracked_entries != nullptr) {
                    tracking::store_entry(data.tracked_entries, tid,
                        static_cast<uint16_t>(domain_idx),
                        new_position[reg_idx], data.tracked_epoch);
                }

                // Bond-phase artifact (bond_storage_plan §2): publish the
                // survivor permutation old slot -> new slot. The bond row
                // scatter rides it; leavers'/dead entries stay stale
                // (consumers gate on leave_flags). Predicated off in
                // bond-free worlds — zero traffic.
                if (data.workspaces.m_bond_off != 0) {
                    const int old_idx = thread_idx + reg_idx * BLOCK_SIZE;
                    data.workspaces.workspace(domain_idx)->molecules_data
                        .old_to_new[old_idx] = new_position[reg_idx];
                }
            }
        }
    };
}
