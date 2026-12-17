# Pre-D — DomainSetController (spawn/remove relocation + CameraController rename)

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). A **pre-D refactor**, not in
the original `A → M → B → D` staging: it lands the domain-set owner (`DomainSetManager`
in `architecture.md`) early, as `DomainSetController`, and pulls molecule content edits
(spawn/remove) out of the physics engine into the domain-management layer. Behaviour-
preserving; de-risks D1 (one fewer thing to move during the threading work) and makes
`WorldSimulationManager` a truly pure physics service.

> **STATUS: IMPLEMENTED — C++ verified; Unity spawn verified by the user (remove
> untested but pure relocation).** Two steps: (1) rename `CameraController` →
> `DomainSetController` (build clean; A/B golden PASS); (2) content editor +
> kernel re-namespace (build clean; A/B PASS; full-Update no crash; Unity spawn OK).
> The kernels moved to `domains_management::content` via a new `content_import.h`
> (clean layering: content → core + data_set, no physics_engine dependency;
> `double4_16a`/`make_double4_16a` are CUDA-global, no alias needed). Committed
> alongside this doc reconcile.

## Why

- `WorldSimulationManager` (physics, meant to be *pure mechanism*) currently hosts the
  spawn/remove kernel launchers — a mechanism/policy leak. It should just run the step.
- The B3 shrink already reduced `CameraController` to its existence core (rebuild +
  paging + camera state), so it *is* the `DomainSetManager`/`DomainSetController` core
  already — renaming + absorbing content is now a small, clean move.
- Per `architecture.md`: `DomainSetManager` owns domain-set *existence* AND *content
  (spawn/remove)*; the content kernels re-home from `physics_engine` to
  `domains_management::content`; WSM sheds spawn/remove.

## Decisions (locked)

| # | Decision |
|---|---|
| Name | `CameraController` → **`DomainSetController`** (it is a controller; stays in the `orchestration` namespace + the `2_Orchestration\3_Controllers` filter). |
| Content shape | spawn/remove sit behind ONE top-level interface **`DomainContentEditor`** that `DomainSetController` owns-and-delegates-to (single client → single-writer intact) — NOT inlined into the controller. |
| Content home | `DomainContentEditor` + the two kernels live in a new filter **`3_DomainsManagement\4_ContentEdit`**, namespace **`domains_management::content`**. |
| Ownership | `SimulationInitializer` owns `unique_ptr<DomainContentEditor>` and injects a raw pointer into `DomainSetController`'s ctor (house convention: initializer owns, injects raw). |
| SpawnBuffer | `spawn_buffer.h` (`data_set::SpawnBufferStorage`) stays in `1_DataSet\2_Structures` (a data struct the editor merely uses). |
| Validation | `DomainContentEditor` takes the WHOLE spawn (incl. molecule-type validation → gets the molecule-type count) — the world→domain resolve already needs its `ActiveDomainsIndex`. |
| Camera field | `current_camera_info` → `set_camera_info`; `getCurrentCameraInfo()` → `getSetCameraInfo()` (clarity: it is the *applied* set-camera, the publisher's `set_camera` stamp). |

Not this step (D-concerns): the `enqueue + return 1` async contract, removing the
spawn/remove `cudaDeviceSynchronize` (a hot-path barrier), and the CommandInbox in
front of `updateCamera`. This step keeps the current synchronous contract — pure
relocation.

## Architecture

```
Sim (API)
└── SimulationInitializer  (owns; injects raw)
    ├── DomainSetController   (orchestration; existence + camera state; owns-delegates content)
    │      └── DomainContentEditor*  (injected)
    ├── DomainContentEditor   (domains_management::content; spawn/remove mechanism)
    ├── SimulationController  (update orchestration + spacing + debug; sheds spawn/remove)
    ├── WorldSimulationManager (pure physics; sheds spawn/remove)
    └── SnapshotPublisher / SnapshotBuffer / UnityBufferFiller (unchanged)
```

### `DomainSetController` — `2_Orchestration\3_Controllers\DomainSetController`

Files `domain_set_controller.{h,cu}` (renamed from `camera_controller.{h,cu}`).
Namespace `particle_craft::orchestration`.

- **Existence (unchanged from the B3 CameraController):** `update_camera_active_domains`,
  `active_calculator`/`storage_calculator`, refs to `ActiveDomainsIndex` /
  `StorageController` / `ConstantActiveDomainsRegistry`, `storage_margin` /
  `invisible_halo_domains_margin` / `current_world_index` / `setWorldIndex`,
  `updateCamera(x,y,w,h)` (synchronous rebuild entry).
- **Camera state:** `set_camera_info` (was `current_camera_info`); `getSetCameraInfo()`
  (was `getCurrentCameraInfo()`) — read by `SnapshotPublisher` for the `set_camera` stamp.
- **Content (new):** holds `DomainContentEditor* m_content_editor` (injected, non-owning);
  `spawnMolecules(requests,count,results)` / `removeMolecules(rect)` **delegate** to it.

### `DomainContentEditor` — `3_DomainsManagement\4_ContentEdit`

Files `domain_content_editor.{h,cu}`. Namespace `particle_craft::domains_management::content`.
The single top-level interface for molecule content edits (the relocated bodies of the
old `SimulationController::spawn/removeMolecules` + the inlined WSM kernel launches).

- **Owns** `SpawnBufferStorage` (was in `SimulationController`).
- **Holds** `ActiveDomainsIndex*` (world→domain resolve, `CurrentDomainsData`, offsets)
  and the molecule-type count (validation).
- `spawnMolecules(requests,count,results)`: CPU validation (type range, world→domain
  resolve, fill `SpawnBuffer`) → upload → launch `content::spawnMoleculesKernel` →
  write results. (Synchronous; keeps today's `cudaDeviceSynchronize` for now.)
- `removeMolecules(x1,y1,x2,y2)`: resolve data + offsets → launch
  `content::removeMoleculesKernel`. Returns `1` (as today).

### Kernels — `3_DomainsManagement\4_ContentEdit`, `domains_management::content`

`spawn_molecules_kernel.cuh` / `remove_molecules_kernel.cuh`: namespaces
`physics_engine::spawn` / `physics_engine::removal` → `domains_management::content`.
Kernel signatures unchanged.

### Shed

- `WorldSimulationManager`: **remove** `spawnMolecules` / `removeMolecules` (+ their
  includes of the kernels) → pure physics.
- `SimulationController`: **remove** `spawnMolecules` / `removeMolecules` and the
  `SpawnBufferStorage spawn_storage` member. Keeps `update()`, `setDisplayMode`, the
  molecule-spacing helpers, and the debug methods. Its `CameraController*` member
  becomes `DomainSetController*` (used for `getSetCameraInfo()`).
- `Sim`: `spawn/removeMolecules` route to `DomainSetController` (was `SimulationController`);
  `camera_controller` member → `domain_set_controller` (`DomainSetController*`).

## Wiring (files touched)

- Rename: `camera_controller.{h,cu}` → `domain_set_controller.{h,cu}` (class + namespace-
  local names; filter rename `…\CameraController` → `…\DomainSetController`).
- New: `domain_content_editor.{h,cu}` (+ `Sim.vcxproj` / `.filters`, new filter
  `3_DomainsManagement\4_ContentEdit`).
- Move `spawn_molecules_kernel.cuh` / `remove_molecules_kernel.cuh` to the new filter +
  re-namespace (`6_PhysicsEngine\1_Spawn` → `3_DomainsManagement\4_ContentEdit`).
- `world_simulation_manager.{h,cu}`: drop spawn/remove.
- `simulation_controller.{h,cu}`: drop spawn/remove + `spawn_storage`; `CameraController*`
  → `DomainSetController*`; `getCurrentCameraInfo()` → `getSetCameraInfo()`.
- `simulation_initializer.{h,cu}`: build `DomainContentEditor`; inject into
  `DomainSetController`; `initializeCameraController` → `initializeDomainSetController`;
  `getCameraController()` → `getDomainSetController()`.
- `Sim.{h,cu}`: member + getter rename; route spawn/remove to `DomainSetController`.

## Sequencing

1. Rename `CameraController` → `DomainSetController` (file/class/filter/field) + fix all
   references. Build + SimTests (A/B) — behaviour identical.
2. Add `DomainContentEditor` + move the kernels (namespace + filter); relocate the
   spawn/remove bodies from `SimulationController` + inline the WSM launches; wire
   `DomainSetController` → editor and `Sim` → `DomainSetController`; drop spawn/remove
   from WSM + SimulationController. Build + SimTests.
3. Verify spawn/remove still work (SimTests has spawn/remove-exercising scenarios; else
   a smoke check) + A/B golden PASS.
4. Reconcile docs (architecture.md: mark this pre-D step done).

## Verification

- VS2022 Rebuild clean (namespace/filter moves; `DomainWorkspace` layout unchanged, so a
  normal build after touching the instantiating `.cu` may suffice — Rebuild to be safe).
- SimTests A/B golden PASS (physics untouched); a spawn/remove path runs without crash /
  CUDA error.
- No behaviour change (pure relocation). Unity unaffected (API surface identical).
