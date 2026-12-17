# Step M — Runtime two-layer (back-domain) toggle

> **STATUS: IMPLEMENTED & committed (`9f8a8c9`).** Verified: VS2022 Rebuild clean;
> SimTests A/B golden PASS (two-layer identical; one-layer smoke clean). Final names:
> the runtime flag is `SimSettings.generalSettings.simulateTwoLayers` (1 = two-layer
> = default); the layout bit is `DomainSlotLayout.has_back == DomainTopology.two_layers`.
> The body below is the original spec; where it still says `include_back`, read the
> Vocabulary note and the architecture "Step M — implemented" table for the shipped
> names. ParticleCraft (Unity consumer) is updated in lockstep.

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). **Behaviour-preserving by
default** (two-layer mode reproduces today's behaviour exactly); the one-layer
path activates only when a library user passes `simulateTwoLayers = 0` at init.

Inserted into the staging as a prerequisite of B:
`A → M → B1→B2→B3 → D1 → D2…D6`. M comes before B because the snapshot's
per-slot **layer count** (`include_back ? 2 : 1`) must be a runtime fact known at
snapshot allocation — so the snapshot is designed against the topology, not a
hardcoded 2-layer assumption.

## Why this step exists

Each domain *slot* physically holds **two** `Domain` structs — `back` and
`front` — laid out adjacently in a storage page
(`[back | front | DomainOffsets | pad]`, `domain_slot_layout.h:16`). The
simulation **steps only `front`** (`world_simulation_manager.cu:82` builds
`front_data_set` only); render draws **both** as two z-offset layers
(`visual_pipeline.cu:352`, z = −2.0 back / 0.0 front). So `back` is, today, a
**static second render layer** that doubles domain VRAM.

Two facts make this worth a toggle:

1. **`back` is currently never populated.** All world-gen strategies
   (`uniform_fill_strategy.cu:19`, `flow_fill_strategy.cu:19`,
   `empty_world_strategy.h:24`) fill **only `d_front_template`**; the broadcast
   copies the whole `[back|front]` template, but the back half is zeros →
   `molecules_count == 0` → the back layer **renders nothing**. For atoms,
   `PopulateVisualData` runs only on `front_workspace`, so back atom-visual is
   never filled either. Back is pure dead weight as it stands.
2. The user wants to **keep `back` as a real future feature** (a meaningful
   second layer / possible integrator double-buffer), so it **must not be
   deleted** — it must be a **runtime** option the library user controls at init
   (not compile-time), so a session that doesn't need it pays no VRAM.

This step delivers the **structure** (back exists / does not exist, memory
allocated / not). Making the back layer *show distinct content* (fill
`d_back_template`, populate back-visual, optionally swap roles) is a **separate
future step**, explicitly out of scope here.

## Goal

Introduce a runtime `include_back` flag, sourced from `SimSettings` at init,
threaded **by value** (decision R5a — no global) to the subsystems that need it,
so that when `false`:

- storage pages allocate a **single-domain** slot (≈ −`sizeof(Domain)`/slot);
- the active-set **does not allocate** `d_back_auxilary_data`
  (≈ −`sizeof(DomainWorkspace)` × ACTIVE capacity — the single largest GPU line);
- render draws **only** the front layer;
- the simulation runs unchanged (it never used back);
- save/load round-trips the flag and refuses to byte-restore a page across a
  topology mismatch.

When `true`, behaviour is **byte-for-byte today's**.

## Scope

**In:**
- New `DomainTopology` POD (the single source of truth for `has_back` /
  `layer_count()`), threaded by value from `SimSettings`.
- `DomainSlotLayout`: add runtime `has_back`; make `front_offset` /
  `offsets_offset` / `slot_size` / `template_size` / `resolve` depend on it.
- Thread the flag: `SimSettings` (SharedDefs) → settings codec → init →
  `add_world` → `SpatialPageManager` → `DomainSlotLayout`; and separately →
  `ActiveDomainsIndex`/`DomainWorkingSet` (alloc gate) → `CameraController`
  (render gate).
- Active-set: conditional allocation of `d_back_auxilary_data`.
- Sim gates: relax the `back != nullptr` requirements (back is unused by sim).
- Render: gate the back layer (skip prepare + kernel; front `base_offset = 0`;
  count = front only).
- Save/load: add a topology field to `SppPageMetadata`, validate on load.
- `Sim.vcxproj` + `.filters` for the new `domain_topology.h`.

**Out (do NOT do here):**
- Making the back layer **meaningful** (filling `d_back_template`, populating
  back-visual, role-swapping). Future step.
- Runtime-izing `ACTIVE_/VIEWED_DOMAINS_MAX_COUNT` / `DOMAINS_INITIAL_COUNT`
  (separate, independently Easy/Trivial — not needed for this step).
- Snapshot work (B). M only guarantees the topology is a runtime fact B can read.
- Dropping the `d_back_pointers` pointer array (kept — see below).

## Current state (verified) — the complete set of back-aware sites

| # | Site | Role of back | Action under `include_back=false` |
|---|------|--------------|-----------------------------------|
| 1 | `domain_slot_layout.h:22-37` | `slot_size = 2*block + offsets`; `resolve → {d_back,d_front,d_offsets}` | geometry collapses to 1 domain (this is the single source of the 2× doubling) |
| 2 | `spatial_page_manager.cu:35,41-43` | `template_size = 2*block`; `strategy->prepare(back,front,…)` | `template_size = 1*block`; back ptr = nullptr |
| 3 | `domain_initializer.cu:101-104,124` | broadcast base = `slots[i].d_back`; `template_words = 2*block/16` | base = slot base (front); fewer words |
| 4 | `domain_working_set.cu:42,65` | `allocAndInit(&d_back_auxilary_data, capacity)`; `add_domain` writes `h_back_pointers` | **do not allocate** `d_back_auxilary_data` (the big win); `h_back_pointers[i] = nullptr` |
| 5 | `storage_controller.cu:90` | `DomainPointers(slot.d_back, slot.d_front, slot.d_offsets)` | `d_back` = nullptr from `resolve` |
| 6 | `camera_controller.cu:146-163` + `visual_pipeline.cu:245-375` | back-layer prepare + back kernel; front `base_offset = back_total` | skip back prepare + kernel; front `base_offset = 0`; `getParticleCount` = front only |
| 7 | `current_domains_data.h:47-54` + `world_simulation_manager.cu:75-78` | `isValid()` / `update()` early-return require `back != nullptr` | **relax/remove** the back requirement (back is never read by the step) |
| 8 | `cache_manager.cu` (save/load) + `serialize_manager.h:18` | page blob = whole-slot bytes (`gpu_bytes = count*slot_size()`); validates only `domain_block_size` | add topology field to metadata; validate; reject mismatch |

Bounded: **8 sites, 6 subsystems.** No fixed-size C array is dimensioned by the
back factor; every back allocation already keys off runtime `slot_size()` or a
single explicit alloc.

**Deliberately NOT changed:** the working-set pointer block
(`TripleArrayLayout<void*,void*,DomainOffsets*>`, `triple_array_layout.h`). The
back pointer array costs `8 B × capacity` (= 64 KB at 8192) — negligible. Keeping
it avoids reshaping the layout; we simply leave `h_back_pointers` filled with
`nullptr` when back is off. The expensive line is `d_back_auxilary_data`
(`DomainWorkspace` is large — `verlet_partners[…][LJ_PER_DOMAIN_LIMIT]`,
`win_spatial`, visual), which we skip.

## Architecture (LOCKED — confirm before coding)

### `DomainTopology` — single source of truth (R5a)

A small POD, **not** an abstraction layer and **not** a member of
`DomainSlotLayout`. It is the *policy* (one fact); `DomainSlotLayout` is the
*storage mechanism* derived from it.

```cpp
// domain_topology.h   (namespace particle_craft::domains_management)
struct DomainTopology {
    bool two_layers = true;               // runtime; default true = today's behaviour
    int  layer_count() const { return two_layers ? 2 : 1; }   // for render / snapshot
};
```

Vocabulary: at the **policy/boundary** level the fact is "two layers vs one"
(`SimSettings.simulateTwoLayers`, `DomainTopology.two_layers`). At the
**storage-geometry** level (where `d_back` / `back_offset` already live) it reads
as "the back domain block is present" (`DomainSlotLayout.has_back`). They are the
same bit: `layout.has_back == topo.two_layers`. We keep both vocabularies because
the back/front terminology is entrenched in storage/working-set code and renaming
it is out of scope.

Created **once** in `SimulationInitializer::initialize` from
`SimSettings`, threaded **by value** to the three consumers that branch on it
(R5a — explicit value-passing, matching how `domain_block_size`/`max_domains`
already flow; no `RuntimeSettings` global read for this fact).

Dependency direction (no cycles, layout never owns topology):

```
            DomainTopology  (policy; created at init from SimSettings)
                  │ (value-passed)
   ┌──────────────┼───────────────┬───────────────┐
   ▼              ▼               ▼               ▼
DomainSlotLayout  DomainWorkingSet  CameraController  (later) SnapshotBuffer
(takes has_back,  (alloc d_back_     (render back-      (layer_count())
 byte math)        auxilary?)         layer?)
```

### `DomainSlotLayout` change

Add the bare `has_back` bool (the one bit it needs for byte math — it does **not**
embed `DomainTopology`, to stay a minimal flat POD value-copied into the
broadcast `__global__`). Add a `template_size()` so the "how many domains per
slot" knowledge lives in **exactly one type** (today it is duplicated in
`spatial_page_manager.cu:35`).

```cpp
struct DomainSlotLayout {
    size_t domain_block_size;
    bool   has_back = true;                                  // NEW
    int    domain_count() const { return has_back ? 2 : 1; }
    size_t back_offset()    const { return 0; }
    size_t front_offset()   const { return has_back ? domain_block_size : 0; }
    size_t offsets_offset() const { return domain_count() * domain_block_size; }
    size_t slot_size()      const { /* aligned(domain_count()*block + sizeof(DomainOffsets)) */ }
    size_t template_size()  const { return domain_count() * domain_block_size; }  // NEW (was 2*block inline)
    DomainSlot resolve(char* base) const {
        return {
            has_back ? static_cast<void*>(base) : nullptr,                 // d_back
            static_cast<void*>(base + front_offset()),                     // d_front
            reinterpret_cast<DomainOffsets*>(base + offsets_offset())      // d_offsets
        };
    }
    char* slot_base_for_broadcast(const DomainSlot& s) const {            // NEW helper
        return static_cast<char*>(has_back ? s.d_back : s.d_front);
    }
};
```

`d_back = nullptr` when off resolves the conflict that the broadcast used
`slots[i].d_back` as the *write base*: the broadcast switches to
`layout.slot_base_for_broadcast(slot)` (= front base when off), and downstream
`DomainPointers.d_back` correctly carries nullptr.

### API surface (R4 — field on `SimSettings`)

`SimSettings` is generated from `SharedDefs/SimSettingsStructures.sdef` (both
C++ and Unity C#) and is already serialized to `settings.json`
(`settings_catalog.cpp`) and re-read by `SimAPI_Load`. Add one field:

```
STRUCT( SimSettings,
    FIELD(SimVisualSettings       , visualSettings)
    FIELD(SimPhysicsSettings      , physicsSettings)
    FIELD(WorldGenerationSettings , generationSettings)
    FIELD(int                     , simulateTwoLayers)   // NEW (int as bool, C-interop; 1=two, 0=one)
)
```

The name is **layer-oriented** (the setting's essence is two-layer vs one-layer
simulation, not "back domains"). Codec (`settings_catalog.cpp`): write
`j["simulateTwoLayers"]`; on load read strict `j.at("simulateTwoLayers")` (no
backward-compat default needed — old saves are not loaded; **no
`SETTINGS_VERSION` bump**). The flag **round-trips through the save** — a loaded
session reconstructs `DomainSlotLayout` with the same `has_back`, so page blobs
are byte-compatible **by construction** (site 8 validation is defense-in-depth).

### Locked decisions

- **R1 — order:** M is its own step, **before B**. ✔
- **R2 — default:** `include_back = true` (full back-compat; today's behaviour). ✔
- **R3 — save/load mismatch:** the flag rides `settings.json` (round-trips), so a
  normal load is always consistent. As defense-in-depth, add the topology to
  `SppPageMetadata` and **hard-reject** a page whose stored topology ≠ the
  session's (clear error, no silent mis-restore). No transcoding. ✔
- **R4 — flag home:** a new `int simulateTwoLayers` field on `SimSettings`
  (SharedDefs), threaded into init. ✔
- **R5 — carrier:** `DomainTopology` POD as the single source; **value-passed**;
  `DomainSlotLayout` holds only the bare `has_back`; render/snapshot/active-set
  each read the topology, none depends on `DomainSlotLayout`. ✔

## Implementation plan (ordered, each stage keeps `true` behaviour identical)

Every stage below leaves `include_back = true` byte-identical to today, so
SimTests can verify after each. Only a client passing `false` exercises the new
path.

1. **`DomainTopology` type.** New `domain_topology.h` (namespace
   `particle_craft::domains_management`). Update `Sim.vcxproj` (`<ClInclude>`) +
   `.filters` (same filter as `domain_slot_layout.h` — `3_DomainsManagement…`;
   confirm by neighbour). No behaviour change.

2. **API plumbing (flag in, default true).**
   - `SharedDefs/SimSettingsStructures.sdef`: add `FIELD(int, simulateTwoLayers)`
     to `SimSettings` (regenerates C++ + C# structs).
   - `settings_catalog.cpp`: `write` + `loadFromFile` (`.value(...,1)` default);
     optionally bump `SETTINGS_VERSION`.
   - `SimulationInitializer::initialize`: build
     `DomainTopology topo{ settings.simulateTwoLayers != 0 }`; hold it for the
     calls below. (Unity-side: set the field; default 1.)

3. **`DomainSlotLayout` (default `has_back=true`).** Add `has_back`,
   `domain_count()`, `template_size()`, `slot_base_for_broadcast()`; make offsets
   derive from `domain_count()`; `resolve` returns `d_back = has_back?base:nullptr`.
   With the default, all existing call sites are unchanged.

4. **Storage threading.**
   - `StorageController::add_world(strategy, sizeof(Domain), topo.two_layers)`
     (`storage_controller.cu:30`, signature + header).
   - `SpatialPageManager::initialize(..., bool has_back)`
     (`spatial_page_manager.cu:23`): `layout = DomainSlotLayout{ block, has_back }`;
     `template_size = layout.template_size()`; `strategy->prepare(back_ptr,
     front_ptr, ...)` — pass `back_ptr = has_back ? d_template : nullptr` (strategies
     already ignore back, so this is cosmetic but honest).
   - `domain_initializer.cu:104`: base = `layout.slot_base_for_broadcast(slots[i])`;
     `template_words = template_size / sizeof(int4)` already derives from the
     (now smaller) `template_size`.
   - `SimulationInitializer::initializeStorageController`: pass `topo.two_layers`.

5. **Active-set conditional alloc.**
   - `DomainWorkingSet(int capacity, bool has_back)` (`domain_working_set.*`):
     allocate `d_back_auxilary_data` **only if** `has_back`; `get_back_auxilary_data()`
     returns nullptr when off; `add_domain` writes `h_back_pointers[i] =
     has_back ? d_back : nullptr` (the pointer array stays allocated — cheap).
   - `ActiveDomainsIndex(int max, bool has_back)` → forwards to `DomainWorkingSet`.
   - `SimulationInitializer::initializeActiveDomainsIndex`: pass `topo.two_layers`.

6. **Sim-gate relaxation.** `current_domains_data.h:47` `isValid()` and
   `world_simulation_manager.cu:75` `update()` early-return: drop the
   `back_accessor.domains != nullptr` / `back_auxiliary_data != nullptr`
   requirements (back is never read by the step; front + neighbors suffice). Safe
   with back on or off.

7. **Render gate.**
   - `CameraController` gets `bool include_back` (ctor) — used to skip the back
     `prepare(...)` (`camera_controller.cu:158`) and to tell the pipeline.
   - `VisualPipeline::prepare/render`: when back disabled, skip the back prefix
     sum + back kernel; front `base_offset = 0` (pass nullptr like the back layer
     does today); `getParticleCount` returns front only. Cleanest: a runtime
     `bool draw_back` member set at construction.
   - `SimulationInitializer::initializeCameraController`: pass `topo.two_layers`.

8. **Save/load versioning.** `SppPageMetadata` (`serialize_manager.h:18`): add
   `int32_t domain_count` (or `bool has_back`). `SpatialPage::collect_metadata`
   sets it from `layout`. On load (`cache_manager.cu`, where
   `domain_block_size` is validated ~`:93`): also compare topology; on mismatch
   **reject with a clear error** (no byte restore into a different layout).

## VRAM reclaim (when `include_back=false`)

1. **Pages / cache:** −`sizeof(Domain)` per slot
   (`Domain = Molecules<MOL_PER_DOMAIN_LIMIT=2048>` + types — tens of KB/slot ×
   `PAGE_CAPACITY` × active region pages). Falls out of runtime `slot_size()`.
2. **`d_back_auxilary_data`:** not allocated at all —
   `sizeof(DomainWorkspace) × ACTIVE capacity`, the single largest GPU line.

Together ≈ **−50%** of domain-related GPU memory, plus a single-layer snapshot in
step B.

## Acceptance / verification

- Builds clean with the **VS2022** MSBuild (NOT VS18), the **.sln**, Release x64.
  New `domain_topology.h` in `Sim.vcxproj` + correct filter. Header-only `.cuh`/
  `.h` changes: touch the instantiating `.cu` files; incremental Build.
- **`include_back = true` (default):** `SimTests.exe` warmup + profiling, no
  crash, **identical behaviour** (same slot layout, same render, same save bytes).
  A/B golden vs current ~1e-7 where applicable.
- **`include_back = false`:** runs without crash; renders **front only**; reports
  reduced VRAM (measure with `nvidia-smi` / a device-mem probe before/after);
  save → load round-trips (settings.json carries the flag); loading a
  `true`-saved page into a `false` session is **rejected with a clear error**
  (and vice-versa).
- Save/load of a same-topology session restores correctly.

## Remaining minor decision-points (ASK, do not pick alone)

1. **Field placement in `SimSettings`:** top-level `simulateTwoLayers`
   (proposed — it is structural, not purely visual) vs nesting under
   `SimVisualSettings` (where the back layer is a *render* concept). Either works;
   top-level reads as "world structure".
2. **`SppPageMetadata` field:** store `int32_t domain_count` (1/2, future-proof if
   slots ever hold >2) or a plain `bool has_back`? Proposed `domain_count`.
3. **`SETTINGS_VERSION` bump** from 1 → 2 on adding the field (with the
   `.value(...,1)` default this is optional; bump for clarity?).
4. **`DomainTopology` filter** in `.filters`: confirm it sits next to
   `domain_slot_layout.h`.

## Working style (match)

- Respond in Russian; code/docs/identifiers in English.
- No AskUserQuestion popup — ask in plain text.
- Architecture (names/structure/filters/dependencies) is **locked with the user
  first**; draft the implementation, user corrects; **ask before any structural
  choice**; verify against the real code.
- Preserve the `ID3D11Multithread` interop fix and the sync optimization across
  the render-gate change (step 7).
- vcxproj + filters MUST be updated for the new file (project rule); build VS2022
  / .sln / Release x64; do not Rebuild unnecessarily.
- After implementation, reconcile `architecture.md` (new-classes table +
  `DomainSlotLayout`/`DomainWorkingSet` changed-classes) and
  `decouple_sim_render_decisions.md` (staging line `A → M → B…` + a decision
  entry for the runtime back toggle).
