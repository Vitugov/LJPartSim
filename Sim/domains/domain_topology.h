#pragma once


namespace particle_craft::domains_management {
    // ====================================================================
    // DomainTopology — single runtime source of truth for the per-slot
    // layer count (two-layer vs one-layer simulation).
    //
    // Policy value, set once at init from SimSettings.simulateTwoLayers and
    // threaded BY VALUE to the subsystems that branch on it (storage layout,
    // active-set allocation, render). It is NOT an abstraction layer and is
    // NOT embedded in DomainSlotLayout — the layout is a storage mechanism
    // derived from this fact and keeps only the bare bit it needs for byte
    // math (DomainSlotLayout::has_back == DomainTopology::two_layers).
    //
    // two_layers == true reproduces the legacy behaviour (back + front).
    // ====================================================================
    struct DomainTopology {
        bool two_layers = true;

        // Number of physical domain layers per slot (render / snapshot use this).
        int layer_count() const { return two_layers ? 2 : 1; }
    };
}
