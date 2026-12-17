#pragma once

#include <cuda_runtime.h>
#include <cstdint>

namespace particle_craft::physics_engine::lj::pairlist {

    // ========================================================================
    // walk_pairlist — THE single definition of the packed partner-list
    // traversal (pack decode, one-ahead prefetch, 10-bit-delta OOB guard,
    // short-pack termination). Callers today: LJInteractionOperation (force),
    // meter_ppass (u_lj primitive), collision_pairing K1 (min-distance notes);
    // the ChargePairList walk is the planned fourth (the list TYPE is a
    // template parameter — limits come from the type, nothing here is
    // BasePairList-specific).
    //
    // Contract:
    //   - `packed_neighbors` is pack 0, ALREADY LOADED by the caller. The
    //     pack-0 load depends only on dom_idx, so hoisting it to the very top
    //     of the caller's per-site block overlaps its long-scoreboard latency
    //     with the caller's other site loads (the LJInteraction scheduling
    //     pattern) — that hoist is a caller-side decision the walker must not
    //     take away.
    //   - packs 1..N are prefetched one-ahead: the next pack is issued before
    //     the current pack's payload runs, ONLY when the current pack is full
    //     (a non-full pack is the last one) AND the next index is in range —
    //     never a speculative or OOB read.
    //   - `visit(neighbor_win_idx)` runs for every in-range partner, in the
    //     exact stored order (bit-stable accumulation order for callers);
    //   - `on_oob(neighbor_win_idx)` runs for partners whose window index
    //     lands outside `total_win_lj` (10-bit relative-encoding corruption,
    //     see partners_6.h). The force kernel logs VERLET_READ_OOB here;
    //     observers pass a no-op — corruption is logged ONCE, by the owner.
    // ========================================================================
    template<typename PairListT, typename Pack, typename Visit, typename OnOob>
    __device__ __forceinline__ void walk_pairlist(
        const PairListT& pairlist,
        const int dom_idx,
        Pack packed_neighbors,
        const uint16_t win_spatial_idx,
        const int total_win_lj,
        Visit visit,
        OnOob on_oob)
    {
        constexpr int PACKS_LIMIT = PairListT::PARTNERS_STRUCT_LIMIT;
        constexpr int PARTNERS_PER_PACK = Pack::MAX_PARTNERS;

        for (int pack_idx = 0; pack_idx < PACKS_LIMIT; ++pack_idx)
        {
            const auto pack_size = packed_neighbors.size();

            Pack next_pack{};
            if (pack_size >= PARTNERS_PER_PACK &&
                pack_idx + 1 < PACKS_LIMIT) {
                next_pack = pairlist.partners[pack_idx + 1][dom_idx];
            }

            for (int sub_idx = 0; sub_idx < pack_size; ++sub_idx)
            {
                const int16_t relative_idx = packed_neighbors.get(sub_idx);
                const uint16_t neighbor_win_idx =
                    static_cast<uint16_t>(win_spatial_idx + relative_idx);
                if (neighbor_win_idx >= total_win_lj) {
                    on_oob(neighbor_win_idx);
                    continue;
                }
                visit(neighbor_win_idx);
            }

            if (pack_size < PARTNERS_PER_PACK) break;
            packed_neighbors = next_pack;
        }
    }
}
