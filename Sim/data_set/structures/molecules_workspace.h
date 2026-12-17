#pragma once

#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/spatial_data.h"
#include "core/directions_operations.h"
#include "data_set/structures/domain.h"

namespace particle_craft::data_set {
    // Structure for transferring molecules between domains
    struct MoleculesTransfer {

        Molecules<molecules_config::PER_DOMAIN_TRANSFER_LIMIT> transferred_molecules;

        uint16_t    leave_start         [igw::directions::COUNT];
        uint16_t    leave_count         [igw::directions::COUNT];

        // Bond-phase artifact (receiver side): base index the arrivals of a
        // direction were appended at by TransferMolecules (its atomic draw,
        // otherwise forgotten). Arrival i of direction d sits at
        // arrival_start[d] + i and corresponds LINEARLY to the sender's
        // transfer-buffer slot leave_start[opposite] + i — the bond transfer
        // rides that correspondence. Written only when bonds are enabled.
        uint16_t    arrival_start       [igw::directions::COUNT];
    };

    // Helper structure for compacting particles within a domain
    struct MoleculesTransferHelper {

    	bool        leave_flags         [molecules_config::PER_DOMAIN_LIMIT];

        uint16_t    leave_ids           [molecules_config::PER_DOMAIN_TRANSFER_LIMIT];
        int8_t      directions          [molecules_config::PER_DOMAIN_TRANSFER_LIMIT];

        // Bond-phase artifact: the leave slot's position inside its direction
        // group of the transfer buffer (stage 3's atomic draw, otherwise
        // forgotten) — bond packages must land at the SAME positions so the
        // receiver's linear correspondence holds. Written only when bonds are
        // enabled.
        uint16_t    buffer_pos          [molecules_config::PER_DOMAIN_TRANSFER_LIMIT];

        int    total_leaves_count;
    };

    struct MoleculesWorkspace {
        MoleculesTransfer                   transfer;
        MoleculesTransferHelper             transfer_helper;
        DomData::Layout                     chunks;
        WinDataH2                           window;

        // Bond-phase artifact of the chunk sort: survivor's old slot -> new
        // slot (the scatter's Phase 2b knowledge, otherwise register-only).
        // Entries of leavers/dead are STALE — consumers gate on leave_flags
        // first. Written only when bonds are enabled.
        uint16_t                            old_to_new[molecules_config::PER_DOMAIN_LIMIT];

        // Bond-phase artifact of PrepareTransfer: the PRE-transfer molecule
        // count (residents incl. leavers and spawns; arrivals are appended
        // FROM this index by TransferMolecules). The bond scatter splits its
        // tag pass on it: [0, pretransfer_count) = resident plane entries,
        // arrivals take theirs from the sender packages. Written only when
        // bonds are enabled.
        int                                 pretransfer_count;
    };
}
