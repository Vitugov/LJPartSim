# Plan: Unity client — from test stand to minimal working application

## Context & approach
Turn the ParticleCraft Unity client (currently auto-inits in OnEnable, single hardcoded scenario,
no menu/pause) into a minimal app: boot → overlay menu → New/Load → play → pause → save/load → quit.

**Two-stage workflow (agreed):**
1. **Functional build (this plan, U0–U5):** everything works, placeholder visuals only. Built on the
   locked UI standard so it's already resolution-correct.
2. **Design integration (U6):** user brings Claude Design materials (HTML export + 1920×1080 PNGs +
   token sheet + optional font); we apply tokens/layout/icons. Logic untouched.

**Locked UI standard (verified via spike):** Screen Space - Overlay canvas + Canvas Scaler
**Scale With Screen Size, ref 1920×1080, match 0.5** + **TMP (SDF)** text + Layout Groups/anchors
(no hand-placed pixels, no RectTransform scaling for size). Keep visual values (colors/fonts/sizes)
in a swappable layer so U6 is re-skin, not rewrite.

**Scope:** ParticleCraft only. **No Sim.dll/C++ changes** — uses existing
SimAPI_LoadSubstances / Initialize / GetSubstancesJson / Save / Load / Shutdown / SetDisplayMode /
UpdateCamera / Update / SpawnMolecules / RemoveMolecules.

## Agreed design decisions
- **One scene**, overlay menu = both boot screen and pause menu. Cold start shows the overlay over
  no simulation (Resume disabled); New/Load starts/replaces the sim and closes the overlay.
- **Pause = hard freeze:** skip SimAPI_Update AND SimAPI_UpdateCamera; disable camera + edit tools.
  Only the menu overlay is interactive. (Atoms mode depends on per-step LJ-site rebuild → stale if
  not stepping, hence hard freeze.) Last frame stays on screen.
- **No explicit restart** (New Simulation covers it). **Load shows a confirm** (replaces world).
- **All saves blocking** (consistency: blocking prevents domain paging racing the cached-file copy).
  In-menu saves are during pause (freeze invisible); in-play saves (autosave, quick-save) cause a
  brief freeze — accepted.
- **Autosave:** periodic only (no on-quit trigger), toggle in menu (default ON), interval ~120 s
  *(default — easily changed)*. Dedicated `autosave` slot.
- **Manual save slots:** 3 *(default)* + the `autosave` slot. Load lists all with name + timestamp.
- **New-sim form adaptive per strategy:** gravity (common) + per-strategy params:
  FlowFill → substance, density, flowSpeed, direction; UniformFill → substance, density,
  temperatureFactor; Empty → none. Substance chosen by **name** (dropdown from substances.json);
  mapped to the int `particleType` index by array order (index stays valid — substances.json
  travels with saves).

---

## Phase U0 — Lifecycle refactor (foundation)
Decouple init from OnEnable; introduce an explicit lifecycle so New/Load/Pause/Quit reuse one path.

- **`SimulationController` (new MonoBehaviour or refactor of ParticleSimulation):** state machine
  `AppState { Menu, Running, Paused }`. Methods:
  - `StartNewSimulation(SimSettings)` — LoadSubstances (already loaded once) → Initialize →
    renderer (re)register → state=Running.
  - `LoadSimulation(string slot)` — SimAPI_Load(dir) → renderer.ReinitializeAfterLoad → restore
    client settings → state=Running.
  - `Pause()` / `Resume()` — toggle Paused; gate the Update loop.
  - `StopToMenu()` — SimAPI_Shutdown → state=Menu (overlay shown).
  - `Quit()` — shutdown + Application.Quit.
- **Update loop gated by state:** only when `Running` call SimAPI_Update + cameraManager.UpdateCamera
  + renderer.UpdateRenderer; in Menu/Paused skip them (frozen frame). Camera input + edit tools
  enabled only in Running.
- Refactor the OnEnable init sequence into a reusable `InitializeRenderPipeline()` shared by
  StartNew and Load (handles renderer register + DomainGridRenderer + camera). Reuse the existing
  `ParticleRenderer.ReinitializeAfterLoad` for the post-(re)init render registration.
- Cold start: OnEnable no longer auto-starts a sim — it shows the overlay in Menu state.

**Check:** scene loads into menu (no sim); New starts a sim; pause freezes; quit-to-menu shuts down
cleanly; New again works (no leaks / double-register).

## Phase U1 — Pause/menu overlay (functional)
- Overlay Canvas (Overlay + Scale With Screen Size 1920×1080) + a `PauseMenuController`.
- Buttons: **Resume / New Simulation / Load / Save / Quit** + **☑ Autosave** toggle.
  Enable rules: Resume + Save active only when a sim exists (Running was entered); New/Load/Quit
  always. Esc toggles Pause + overlay (in Running/Paused); in Menu, Esc does nothing.
- Opening the overlay calls `Pause()`; Resume/closing calls `Resume()`.
- Placeholder visuals (default TMP font, simple panel). Vertical Layout Group for buttons.

**Check:** Esc pauses + shows menu; Resume unpauses; button enable-states correct per AppState.

## Phase U2 — New Simulation form (functional)
- `NewSimulationForm` panel: **substance dropdown** (names parsed from SimAPI_GetSubstancesJson —
  reuse/extend the VisualSettingsHelper JSON parse to expose molecule names), **strategy dropdown**
  (FlowFill / UniformFill / Empty), **gravity** input, and **adaptive** strategy fields (show/hide
  per strategy). Create → build SimSettings + WorldGenerationSettings (reuse WorldGenHelper +
  FillStrategyParameters structs) → `StartNewSimulation`.
- Substance name → `particleType` index by array order.

**Check:** each strategy shows the right fields; Empty needs no substance/density; Create launches a
sim matching the chosen params.

## Phase U3 — Save/Load slots + autosave (functional)
- Slot model: `Application.persistentDataPath/saves/<slot>` (`autosave`, `slot1..slot3`).
- **Save panel** (from menu): pick a manual slot → blocking SimAPI_Save + write ClientSettings.
- **Load panel** (from menu): list slots (name + timestamp from folder/metadata), confirm → blocking
  SimAPI_Load via `LoadSimulation`.
- **Autosave:** timer (~120 s) when Running + toggle ON → save to `autosave` slot (blocking).
- **Quick-save** (HUD, U4): save to a `quicksave` slot, blocking.
- **Disk indicator:** since blocking save freezes the frame, flash a "💾 saved" indicator for ~1 s
  *after* the save returns (placeholder icon in U; real icon in U6).

**Check:** save→load round-trip in-app restores world + camera + display mode; autosave fires on
interval; load confirm works.

## Phase U4 — In-game HUD (functional)
- HUD Canvas/elements (same standard): **particle count** (from UpdateCamera return), **pause/play**
  button, **quick-save** button, **Molecules/Atoms toggle** (ParticleRenderer.CurrentDisplayMode).
- Integrate existing **MoleculeSpawner** + **MoleculeDrawer** tool panels into the HUD; disable their
  input while Paused/Menu.
- HUD hidden/non-interactive in Menu and (optionally) dimmed in Paused.

**Check:** particle count updates live; mode toggle switches molecules/atoms; quick-save works;
tools disabled on pause.

## Phase U5 — End-to-end wire-through + functional polish
- Full flow: boot → menu → New (each strategy) → play → spawn/draw → pause → save → load → resume →
  quit-to-menu → New again. No leaks, no double-registration, no CUDA errors.
- Screenshot-iterate for *correctness/layout sanity* only (not final design).

**Check:** the app is usable end-to-end with placeholder visuals.

## Phase U6 — Design integration (after Claude Design materials)
Inputs: HTML export + 1920×1080 PNGs + token sheet (colors/fonts/sizes/spacing/icons) + optional
font file. Steps:
- Produce a short **Unity UI spec** (element → anchor/edge, size, font, color, spacing) from the
  HTML/PNGs; confirm with user.
- Apply tokens: colors, TMP font (bake SDF asset if custom font), font sizes, spacing, corner radii,
  button states (normal/hover/pressed/disabled), icons (pause/play/disk/molecules-atoms).
- Adjust anchors/Layout Group params to match the mockup; replace placeholder panels/sprites.
- Screenshot-iterate to match the mockup. Logic from U0–U5 stays unchanged.

---

## File summary (ParticleCraft, ~new + modified)
- New: `SimulationController` (lifecycle/state) — or refactor of `ParticleSimulation.cs`.
- New: `PauseMenuController`, `NewSimulationForm`, `SaveLoadPanel`, `HudController`, `AutosaveService`.
- Modified: `ParticleSimulation.cs` (gate Update by state; remove auto-start), `ParticleRenderer.cs`
  (reuse ReinitializeAfterLoad on start), `CameraManager`/input handlers (gate by Running),
  `MoleculeSpawner.cs` / `MoleculeDrawer.cs` (disable on pause; integrate into HUD),
  `VisualSettingsHelper.cs` (expose substance names for the dropdown), `SimulationSettings.cs`
  (params now come from the New-sim form, not inspector).
- Scene: `WorldScene.unity` — fix Canvas Scaler to Scale With Screen Size 1920×1080; add menu/HUD
  canvases (or build via controllers).

## Open defaults (easily changed; flag if you want different)
- Manual save slots: 3. Autosave interval: ~120 s, toggle default ON. Quick-save → `quicksave` slot.
- MSAA: consider enabling 4x in the URP asset during U6 for crisper particle/line edges.
