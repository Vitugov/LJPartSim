# ParticleCraft (Unity Client) — Code & Architecture Review, 2026-07-03

Scope: all of `Assets/Scripts` (34 files, ~4.5k lines), 4 custom shaders, codegen (`.sdef` → `.gen.cs`),
`WorldScene.unity`, materials/resources, ProjectSettings. Cross-checked against native `sim_api.h`.
Method: 5 parallel review agents (core/interop, UI, gameplay/settings/save, scene audit ×2) + synthesis.

Legend: **P0** = correctness bug / real crash-race risk, **P1** = robustness gap, **P2** = cleanup/hygiene.

---

## 1. Top findings (bugs)

### P0

**B1. Render feature calls `SimAPI_UpdateUnityBuffer()` unconditionally every frame with no init gate.**
`Rendering/SimulationRenderFeature.cs:48`. The URP feature runs from scene load, in `Menu` state,
and after `StopToMenu()`/`Shutdown()` — safety relies entirely on native-side null checks.
Fix: expose a static `ParticleRenderer.IsRegistered` flag (set in `Init`, cleared on release) and
gate the native call on it.

**B2. Buffer re-registration race on New/Load mid-session.**
`ParticleRenderer.cs:90-95` (`Setup`) releases and recreates `GraphicsBuffer`s synchronously on the
main thread while the render feature may still consume the old native-registered pointers within the
same frame (use-after-release / one-frame stale material binding). Exercised by "New Simulation" /
"Load" from the pause menu. Fix: disable the pass (B1's flag) around `Setup()`, or defer release to a
frame boundary after re-registration completes.

### P1

**B3. `MoleculeDrawer.menu` is null forever → drawing tool stays active under the pause menu.**
`MoleculeDrawer.cs:101-102, 118-119`. `MoleculeDrawer` is scene-placed; `PauseMenuController` is
created later in `ParticleSimulation.OnEnable()`, so the `Awake`-time `FindFirstObjectByType` always
returns null and is never re-queried; the `menu == null` fallback treats it as "menu not shown".
Spawn/delete clicks work through open menus. Fix: lazy re-lookup (or push the reference from
`ParticleSimulation`).

**B4. `SimAPI_GetLastError` / `SimAPI_ClearLastError` / `SimAPI_IsInitialized` are not bound in `SimPlugin.cs`.**
The native error machinery (added in `667572f`) is invisible to the client: every failure logs a
generic "Error while performing operation: X". Also, `ParticleSimulation.state` is the only lifecycle
truth — after a partial-init failure, `StopToMenu()` (guarded by `state == Menu`) can skip
`SimAPI_Shutdown()` and leak the native instance. Fix: bind all three; enrich `CheckResult` with
`GetLastError`; use `IsInitialized` (or an idempotent `Shutdown`) for teardown decisions.

**B5. `StopToMenu()`/`OnDestroy()` never release `ParticleRenderer`'s GPU buffers.**
`ParticleSimulation.cs:186-191, 232-238`. Native `Shutdown()` runs but 7 GraphicsBuffers + D3D
handles survive until the next `Setup()` or app exit, while B1 keeps poking the dead instance.
Fix: add `ParticleRenderer.Shutdown()` and call it symmetrically with `SimAPI_Shutdown()`.

**B6. `SimAPI_SpawnMolecules` P/Invoke has no array-length validation.**
`SimPlugin.cs:109-112`. `results` shorter than `count` = native OOB write into managed memory.
Fix: thin wrapper asserting `requests.Length >= count && results.Length >= count`.

**B7. `GetSubstancesJson()` ignores the second call's return value.**
`SimPlugin.cs:174-181`. Size-then-fill pattern decodes `size` bytes regardless of how many were
actually written. Fix: use the second call's return value as the string length.

**B8. Save/load I/O has zero exception handling and failures are invisible to the player.**
`ClientSettings.cs:20-36`, `SaveLoadPanel.cs:103-107`, `AutosaveService.cs:36`. No try/catch around
`File.*`/`JsonUtility`; no atomic write (truncated `client_settings.json` on crash mid-write);
`DoSave`/`DoLoad` ignore the bool result and `Hide()` regardless; a corrupted save throws on every
autosave tick forever. Fix: try/catch + temp-file-then-rename; keep the panel open and show an error
on failure.

### P2

- **`renderPassEvent` is inspector-editable but the design requires exactly `AfterRenderingOpaques`**
  (`SimulationRenderFeature.cs:79-84`, comment in `CompactParticleUnlit.shader`). Hardcode it or
  assert at startup.
- **Scene `gravity: -0.1` violates the documented sign convention** (`PhysicsSettingsHelper.cs:5-7`
  says the field holds a positive downward magnitude and is negated). Via `DefaultSettings()` the
  engine receives +0.1 (upward). Mostly moot because the field is dead (see §3), but resolve before
  deleting.
- **Escape has no single owner**: `MoleculeDrawer` and `PauseMenuController` both poll
  `KeyCode.Escape` the same frame — one press both cancels the pending draw click AND opens the menu.
- **`EnsureEventSystem()` fallback creates legacy `StandaloneInputModule`**
  (`PauseMenuController.cs:345-349`) while the scene's EventSystem uses `InputSystemUIInputModule` —
  dead path today, landmine tomorrow.
- ~~**Dangling asset reference**~~ — RETRACTED: GUID `ca9f5fa9…` is the Input System package's
  `DefaultInputActions.inputactions` (resolves in PackageCache; the audit agent grepped Assets only),
  and `InputSystem_Actions.inputactions` is registered as the project-wide actions asset
  (`EditorBuildSettings.m_configObjects` + preloaded assets). Input wiring is correct as-is.
- **`RAW_PARTICLE_STRIDE = 12` / `META_STRIDE = 8`** (`ParticleRenderer.cs:38-39`) are hand-kept magic
  strides not tied to the `.sdef` codegen — a native `RawParticle` layout change breaks rendering
  silently. Move these structs into the codegen pipeline.
- **`SimulationSettings.renderMargin` is absent from the scene YAML** (field added after last scene
  save; works only because the default happens to match). Re-save the scene in the Editor.
- **HudController per-frame string allocations** (`HudController.cs:66-69`) — cache last value.
- **Codegen has no staleness guard** — `.gen.cs` only regenerates at build time or manually; a stale
  file is invisible during Editor iteration. `StructParser` silently mis-generates non-char arrays —
  make it error loudly.

---

## 2. Architecture assessment

**Sound:**
- The `.sdef` → codegen → both-sides-include single-source-of-truth interop design is the strongest
  part of the client. Keep it; extend it (strides, `RawParticle`, snapshot meta).
- Camera stack (`MainControlHandler` → `DebugControlHandler` → `UnityCamera` → `SimCamera`,
  orchestrated by `CameraManager`) is clean, unidirectional, documented, matches the code exactly.
- `SimPlugin` / `ParticleSimulation` (lifecycle state machine) / `ParticleRenderer` split is legible;
  `AppState` + `SetState` is a good choke point.
- The programmatic UI is internally consistent (same canvas recipe, widget-helper factoring per file).

**Needs restructuring (ranked):**
1. **UI duplication**: 4 controllers + `MoleculeDrawer` each re-implement `MakeButton/MakeSlider/
   Stretch/SetAnchors/Hex` and a local palette. Palette has drifted: `Ink` is `#45403A` in
   `HudController` but `#3A322A` in `NewSimulationForm`/`SaveLoadPanel`. Extract a shared `UIKit`
   (widget factories) + **`UITheme` ScriptableObject** (palette, typography, sorting orders, sizing).
   This is also the single highest-leverage answer to the "editable settings" requirement.
2. **`PauseMenuController` is both the pause menu and the UI composition root** (creates
   NewSimulationForm, SaveLoadPanel, AutosaveService, HudController in `Awake`). Split out a thin
   `UIBootstrapper`.
3. **Render feature is a hidden global with no lifecycle coupling to the sim** (B1/B2). Introduce an
   explicit "render live" flag owned by `ParticleRenderer`.
4. **Lifecycle asymmetry**: native `Shutdown` without renderer teardown (B5); no
   `SimAPI_SaveInProgress` polling though `Save` is documented as returning before background
   compression finishes.
5. **`SimPlugin` binding surface lags `sim_api.h`** (~20 of ~30 exports bound; missing
   `IsInitialized`, `GetLastError`, `SaveInProgress`, constant-active-domains family). Do a periodic
   diff of exports vs DllImports.
6. **`SubstanceData` and `VisualSettingsHelper` are parallel JSON parsers** with separate caches and
   separate invalidation — merge into one `SubstanceCatalog` with a single `Invalidate()`.
7. **`MoleculeDrawer` (721 lines) does four jobs**: input state machine, GL immediate-mode rendering,
   hex-lattice spawn math, hand-built runtime UI. Split; the geometry code is pure and testable.
8. **Settings flow is forked**: `NewSimulationForm` builds its own physics/worldgen and bypasses
   `SimulationSettings` (see §3) — two sources of truth for "what a fresh world looks like".
9. **Input**: everything uses legacy `Input`, while the Input System package + a broken actions-asset
   reference ride along. Decide: drop the package (set `activeInputHandler` back to old) or migrate.

---

## 3. Settings audit (the explicit ask)

### Dead settings — delete
| Item | Location | Evidence |
|---|---|---|
| `gravity` | `SimulationSettings.cs:18` | `NewSimulationForm.OnCreate` builds its own physics from its own slider; this field only flows through `DefaultSettings()`, which no player-facing path uses. Scene value `-0.1` also violates the sign convention. |
| Flow-Fill block: `particleType`, `densityFactor`, `flowSpeed`, `direction`, `seed` | `SimulationSettings.cs` | Same — the form constructs its own `FlowFill/Uniform/EmptyStrategyParameters`. Inert inspector clutter. (Verify no `StartNewSimulation(DefaultSettings())` path remains, then delete.) |
| `quickSaveSlot` | `ParticleSimulation.cs:32` | Only used by dev `[ContextMenu]` helpers; HUD quicksave uses `SaveSlots.QuickSlot`. Divergence risk — delete the field, use the constant everywhere. |
| `lineMaterial` | `MoleculeDrawer.cs` | Never read; `Awake` builds its own `Hidden/Internal-Colored` material. Delete field **and** the scene-wired `New Material.mat`. |
| `PinnedObject<T>` | `Helpers/PinnedObject.cs` | Zero references (and its Dispose pattern is subtly wrong anyway). A cleanup task chip was spawned for it. |

### Keep (verified live)
`SimulationSettings`: `particleSize`, `viewedDomainsMaxCount`, `renderMargin`,
`invisibleHaloDomainsMargin`, `simulateTwoLayers`, `activeDomainsMaxCount`.
`ParticleRenderer`: `mesh`, `particleMaterial`, `particleBufferSize` (add an overflow warning),
`displayMode`, bounds. Camera: all handler speeds/zoom limits, `cameraScale`. `AutosaveService.intervalSeconds`.
`MoleculeDrawer.gridColor/previewColor`.

### Promote to Inspector (currently hardcoded)
| Value | Location | Suggested home |
|---|---|---|
| Full palette (11 colors, incl. the drifted `Ink`) | 4 UI files + MoleculeDrawer | `UITheme` ScriptableObject |
| Font sizes (11…50), button heights (56…108), panel widths, canvas ref resolution 1920×1080, sorting orders 500/1000/1100 | all UI builders | `UITheme` / `UILayer` constants |
| `SpeedStops` array (0.1…5, ∞) | `HudController.cs:30-31` | `[SerializeField]` or tuning asset — gameplay value |
| New-world slider defaults (gravity 0.35, density 0.5, flow 0.53, temp 0.5, direction 0) | `NewSimulationForm.cs:199-203` | `[SerializeField]` / tuning asset — game-balance values |
| Save-flash duration `1.5f` | `HudController.cs:55` | `[SerializeField]` |
| Frame cap `72`, `vSyncCount 0` | `ParticleSimulation.cs:81-82` | `[SerializeField]` |

### Debug leftovers — decide
- **`DebugControlHandler` (F12 debug camera) is live in release builds** — unlabeled, reachable by any
  player. Gate behind `Debug.isDebugBuild` / `#if DEVELOPMENT_BUILD` or productize as photo mode.
- **`DomainGridRenderer`** — wired but `showGrid: 0`; harmless dormant dev aid, keep or delete with
  `DebugGridDomains.mat`.

---

## 4. Dead code & assets

- **Shaders (3 of 4 unused)**: `IndirectInstancedUnlitURP.shader`, `…withOffset.shader`,
  `…withOffsetAndTransperency.shader` — old per-instance-matrix data model, superseded by
  `CompactParticleUnlit` + lookup buffers. Delete.
- **Materials**: `AtomColor.mat`, `Red.mat` (orphans), `New Material.mat` (wired to a never-read field).
- **Textures**: `center_fade_64.png`, `lit_sphere_edge.png`, `lit_sphere_edge_soft.png` (orphans).
- **Mesh**: `Mashes/Hex.mesh` (orphan; renderer uses the built-in quad). Folder name is also a typo.
- **Scene**: disabled `Directional Light` (URP template leftover; no lit geometry in project).
- **Folders**: empty `Assets/Scripts/CameraNew/`, empty `Assets/Temp/`.
- **Input**: unused `InputSystem_Actions.inputactions`; `activeInputHandler: Both` unnecessary.
- **`UISprites.RoundedRectLeft`** — no call sites (comment mentions a not-yet-built editor pull-out tab; owner's call).
- **The suspected leftover Canvas does NOT exist** — zero Canvas/RectTransform objects in the only
  scene, zero prefabs in the project. It was successfully deleted earlier.

---

## 5. Suggested order of work

1. **Lifecycle/interop hardening** (B1+B2+B5 together — one coherent change: render-live flag,
   symmetric teardown, guarded Setup), then B4 (bind `GetLastError`/`IsInitialized`), B6, B7.
2. **Settings pass**: delete dead fields (§3), fix/remove scene `gravity: -0.1`, re-save scene for
   `renderMargin`, quickSaveSlot → constant.
3. **UITheme + UIKit extraction**: single ScriptableObject for palette/typography/sizing (fixes the
   Ink drift), shared widget factory; promote `SpeedStops` and form defaults.
4. **Save/load robustness** (B8): try/catch, atomic writes, user-visible failure.
5. **MoleculeDrawer**: fix the `menu` null bug (B3) + Escape arbitration; optionally split the class.
6. **Asset/dead-code sweep** (§4) + decide DebugControlHandler gating + input-system decision.
