#pragma once

// The interop surface: ONLY the shared structures + the extern "C" exports.
// Deliberately self-contained — no internal headers (the implementation graph
// lives behind sim_api.cpp), so client TUs and tests compile against the
// same minimal surface Unity marshals to.
#include "shared_structures.h"


// Exporting functions from the DLL
#ifdef _WIN32
#define API_EXPORT __declspec(dllexport)
#else
#define API_EXPORT __attribute__((visibility("default")))
#endif

using LibraryConstants        = particle_craft::core::shared::LibraryConstants;
using SimSettings             = particle_craft::core::shared::SimSettings;
using SimVisualSettings       = particle_craft::core::shared::SimVisualSettings;
using UnityRenderSettings     = particle_craft::core::shared::UnityRenderSettings;
using SpawnMoleculeRequest    = particle_craft::core::shared::SpawnMoleculeRequest;
using SpawnResult             = particle_craft::core::shared::SpawnResult;
using SpawnBondRequest        = particle_craft::core::shared::SpawnBondRequest;
using MechObjectInfo          = particle_craft::core::shared::MechObjectInfo;
using ZoneEntry               = particle_craft::core::shared::ZoneEntry;
using ZoneInfo                = particle_craft::core::shared::ZoneInfo;
using ZoneEntryInfo           = particle_craft::core::shared::ZoneEntryInfo;


#ifdef __cplusplus
extern "C" {
#endif

	// Get the library constants
    API_EXPORT LibraryConstants SimAPI_GetLibraryConstants();

    // Initialize the SIMULATION (step 1 of 2). Graphics is a separate optional
    // step (SimAPI_RegisterUnityRender): without it no snapshot machinery exists —
    // headless runs allocate no snapshot VRAM and pay no per-tick gather;
    // SimAPI_UpdateCamera then returns 0 and SimAPI_UpdateUnityBuffer is a no-op.
    // settings.generationSettings.json = one UTF-8 JSON string
    // {"strategy":"<name>","params":{...}} (the settings.json worldGeneration
    // subtree); it only has to stay valid for the duration of this call.
    API_EXPORT bool SimAPI_Initialize(SimSettings settings);

    // Release the simulation resources
    API_EXPORT void SimAPI_Shutdown();

    // Graphics init (step 2 of 2, optional). First call creates the snapshot
    // channel + the Unity buffer filler and registers the interop buffers.
    // A repeat call re-registers the graphics buffers on the existing stack
    // (device reset / recreated Unity buffer); changing the snapshot capacity
    // or render margin still requires a full re-init (Shutdown or Load).
    // render:  backend interop resources (D3D buffer pointers). Null buffers are
    //          legal — snapshot-only mode (counts/snapshots live, nothing drawn).
    // visual:  backend-agnostic visual policy (snapshot capacity, render margin,
    //          particleSize — the latter is client-side passthrough).
    API_EXPORT bool SimAPI_RegisterUnityRender(UnityRenderSettings render, SimVisualSettings visual);

    // ---- VRAM budget (orchestration/init/vram_budget.h) ----
    // On Windows an allocation past the physical VRAM does not fail: the driver
    // demotes pages to system RAM and the kernels degrade by orders of magnitude
    // with no CUDA error. The library therefore REFUSES to start a world that
    // cannot fit: SimAPI_Initialize / SimAPI_RegisterUnityRender return false and
    // SimAPI_GetLastError carries the numbers and the largest
    // activeDomainsMaxCount that fits. Two gates:
    //   * the policy budget set here (bytes for everything the library
    //     allocates; 0 = none, the default) against the FULL estimate;
    //   * the device's free memory against the part preallocated by the step.
    // The budget is process-wide and sticky (survives Shutdown / Load); set it
    // BEFORE SimAPI_Initialize.
    API_EXPORT void SimAPI_SetVramBudget(unsigned long long bytes);
    API_EXPORT unsigned long long SimAPI_GetVramBudget();

    // Pure arithmetic, callable before SimAPI_Initialize (no device access):
    // the bytes a world with these settings needs — the per-slot workspace
    // preallocated for the whole capacity, the content pages at their worst
    // case for a compact active area, field grids, small tables, and (when
    // includeVisual != 0) the snapshot stack of the graphics step.
    // settings.generationSettings.json is not read.
    API_EXPORT unsigned long long SimAPI_EstimateVram(SimSettings settings, SimVisualSettings visual,
        int bondBufferSize, int includeVisual);

    // The largest activeDomainsMaxCount whose estimate fits budgetBytes with
    // the other settings as given (0 = not even one slot fits). A one-layer
    // world fits roughly twice the slots of a two-layer one — clients derive
    // the capacity from the budget with this call instead of hard-coding it.
    API_EXPORT int SimAPI_GetMaxActiveDomains(SimSettings settings, SimVisualSettings visual,
        int bondBufferSize, int includeVisual, unsigned long long budgetBytes);

    // Exact device memory the library holds right now and its high-water mark
    // (the library's own allocations, content pages included as they load;
    // client-side graphics buffers are not counted). Either pointer may be null.
    API_EXPORT void SimAPI_GetVramUsage(unsigned long long* currentBytes, unsigned long long* peakBytes);

    // make_step: run exactly ONE simulation tick on the owner thread and block
    // until its host-side work completes. Legal only while Paused (the initial
    // state); while Running (after SimAPI_Play) it is a no-op + warning log.
    // = the pre-D1b semantics ("one step per call") — per-frame callers keep working.
    API_EXPORT void SimAPI_Update();

    // Self-driven stepping: the owner thread ticks continuously at its own tempo
    // (Play) / freezes the physics while camera, paging, spawn/remove and render
    // stay fully alive (Pause). The simulation starts Paused after Initialize/Load.
    API_EXPORT void SimAPI_Play();
    API_EXPORT void SimAPI_Pause();

    // Simulation tempo (upper bound for the self-driven Play loop; make_step is
    // never paced). Unit: INTEGRATION timesteps per second. One simulation
    // update = NARROW_PHASE_ITERATIONS (10) integrations, and the loop paces
    // whole updates — the effective cap is quantized to them (e.g. 100 -> 10
    // updates/s). Default after Initialize/Load: unlimited (free-run).
    // value <= 0 is ignored (use SimAPI_Pause to freeze).
    API_EXPORT void SimAPI_SetSimulationSpeedLimit(int integrations_per_second);

    // Measured simulation rate: integrations over the last second (quantized to
    // whole updates; decays to 0 within ~1 s of the last step). Same unit as
    // the limit above.
    API_EXPORT int SimAPI_GetSimulationSpeed();

    // Move the camera view
    API_EXPORT int SimAPI_UpdateCamera(double worldX, double worldY, double viewportWidth, double viewportHeight);

    API_EXPORT void SimAPI_UpdateUnityBuffer();

    API_EXPORT void SimAPI_TestLogging(const char* message);

    API_EXPORT bool SimAPI_IsInitialized();

    API_EXPORT void SimAPI_SetDisplayMode(int mode);

    // Layer display (docs/layer_display_plan.md) — which layers the Unity
    // particle buffer receives: 0 = front only, 1 = back only, 2 = front ahead
    // at full brightness + back behind, dimmed by the shader (DEFAULT). The
    // snapshot always carries both layers; the render fill writes only the
    // visible ones and stamps the mode into `_SnapshotMeta` in the same pass.
    // A one-layer world needs no special casing (back only = nothing shown).
    // Applies from the next render fill; a view setting, NOT saved. May be
    // called before the graphics step (the value is cached). Returns 1 on
    // accept, 0 on a mode outside 0..2 / not initialized.
    API_EXPORT int SimAPI_SetLayerDisplay(int mode);

    // Bond draw count (docs/bond_render_plan.md): the number of RawBond
    // segments the bond buffer holds — Σ of the VISIBLE layers' landed bond
    // totals (>= 1 publish late, the particle count contract), clamped to
    // bondBufferSize. 0 in a bond-free world or without a bond buffer.
    API_EXPORT int SimAPI_GetBondCount();

    // Runtime gravity vector (F6). gx/gy in world units (gy negative = down;
    // gy carries the legacy scalar's semantics). Latest-wins: a slider drag may
    // post every frame, the last value before the next update applies; applied
    // latency <= 1 update. Validation: both components finite and |g| <=
    // GRAVITY_LIMIT (100). Persisted on Save (a tilted world reloads tilted).
    // Returns 1 on success, 0 on invalid input / not initialized.
    API_EXPORT int SimAPI_SetGravity(float gx, float gy);

    // F11 self-gravity strength G (runtime slider; 0 = fully dormant, zero
    // field-kernel launches). Latest-wins, applied from the next update.
    // The field module requires a constant-active zone (G13): with G != 0
    // and no zone the module reports a sticky error once and stays dormant.
    // Validation: finite, G >= 0. Persisted on Save (F11-R12).
    // REJECTED (returns 0, sticky error set) when the world was initialized
    // with intermolecularGravity.enabled == 0 (D8): the feature is statically
    // dead, so the runtime slider has nothing to drive.
    // Returns 1 on success, 0 on invalid input / disabled / not initialized.
    API_EXPORT int SimAPI_SetGravityG(float g);

    // ------------------------------------------------------------------------
    // Simulation LAYERS (two-layer worlds). A world initialized with
    // generalSettings.simulateTwoLayers = 1 simulates two independent parallel
    // layers (0 = front, 1 = back) that never interact (no LJ, no fields, no
    // reactions across them). The seven layer-addressed methods below take an
    // int `layer` as their LAST argument (so a C# binding can default it to 0):
    // SpawnMolecules, RemoveMolecules, AddThermoZone, ClearThermoZonesInRect,
    // SetThermoBrush, SetForceHand, GetDomainTemperatures.
    // Convention: layer 0 = front (the default), layer 1 = back. A layer
    // outside {0,1}, or layer 1 in a one-layer world, is a LOUD reject: the
    // export returns its failure value (0 / -1), sets the sticky GetLastError,
    // and for SpawnMolecules stamps every result with SPAWN_INVALID_LAYER.
    // Everything else (settings, gravity, catalogs, openBoundary, monitoring
    // toggle, save/load) is layer-agnostic: physics is shared. The DEBUG dump
    // harness is fully layer-aware: DebugPrepareLJ / DebugDumpMolecules /
    // DebugDumpFieldAccel each take a layer (DebugRunLJAndDump inherits the layer
    // its paired PrepareLJ latched), all defaulting to front.
    // ------------------------------------------------------------------------

    // Placing molecules into the simulation
    // requests — array of spawn requests (allocated by Unity)
    // count — number of requests
    // results — array of results (allocated by Unity, filled by the DLL)
    // layer — 0 = front (default), 1 = back (two-layer worlds only)
    // bonds/bondCount — OPTIONAL bond list (solid authoring S2): one record
    //   per bond between two molecules of THIS batch (indices into requests,
    //   site ordinals inside each type); the library materializes both
    //   catalog halves. (nullptr, 0) = no bonds.
    // autoBonds — nonzero: the library derives the bond list itself (every
    //   site pair of the batch inside the formation window sigma..sqrt(2)*sigma);
    //   mutually exclusive with an explicit list; batch capped at
    //   SPAWN_AUTO_BOND_BATCH_LIMIT.
    // Returns the number of successfully placed molecules.
    // NOTE: OK statuses are optimistic (enqueue + return): a request may still
    // be silently dropped GPU-side — out of the active bounds, or inside the
    // FROZEN SKIN of a paging seam (content edits there are forbidden: the skin
    // must stay identical to its frozen storage copy). In open-boundary mode
    // (generalSettings.openBoundary=1) there is no skin and no skin rejection.
    // A bad layer stamps every result SPAWN_INVALID_LAYER and returns 0.
    // BONDED batches are ATOMIC and born MATURE (no intro-λ ramp; the body is
    // relaxed by construction): any bond-list error stamps every result
    // SPAWN_INVALID_BOND, sets the sticky error and returns 0 (nothing
    // spawns); owner-side, if ANY molecule of a bonded batch cannot be placed
    // (out of bounds / frozen skin / pool or bond-row capacity) the WHOLE
    // batch is refused with a loud log — a half body with dangling
    // half-records must not exist. Requires a bond-enabled world.
    // Birth bonds are BASELINE state: no formation heat is booked (weld
    // existing matter with the BondZone instead).
    API_EXPORT int SimAPI_SpawnMolecules(const SpawnMoleculeRequest* requests, int count, SpawnResult* results, int layer,
                                         const SpawnBondRequest* bonds, int bondCount, int autoBonds);

    // Removing molecules in a rectangular area (world coordinates), on `layer`.
    // Returns 1 on enqueue, 0 on error / bad layer / per-update rect budget
    // exceeded (loud). Frozen-skin molecules are never removed (same
    // storage-consistency rule as SpawnMolecules); mech payloads are never
    // removed here (mech matter is removed only by RemoveMechObject/decay).
    // S3 (the unified death channel): the removal takes effect at the NEXT
    // update's preparation (including a paused refresh) — it rides the same
    // channel as every molecule death, so in bond worlds the removed
    // molecules' bond rows die with them AND their partners' half-records
    // are dropped the same update (the obituary discipline; no zombie halves).
    API_EXPORT int SimAPI_RemoveMolecules(double x1, double y1, double x2, double y2, int layer);

    // BondZone (solid authoring S4): a ONE-SHOT forced-formation zone — for
    // BOND_ZONE_UPDATES (30) simulated updates, pairs whose BOTH molecules
    // are inside the rect bypass the temperature (liq) gates of bond
    // FORMATION: cold solid seams weld. Everything else stands (distance
    // window, maturity, capacity, bondable, one-bond-per-molecule-per-round)
    // and the STANDARD formation heat is booked — welding heats the seam
    // (mass-zoning a whole body is a latent-heat bomb; spawn bonded bodies
    // with SpawnMolecules instead). Works in formation-off worlds (only the
    // zone welds; nothing else forms). A paused world burns no lifetime.
    // Returns the number of covered ACTIVE domain cells (> 0), or 0: not a
    // bond world / zone budget (8 per layer) full / rect outside the active
    // set / bad layer.
    API_EXPORT int SimAPI_AddBondZone(double x1, double y1, double x2, double y2, int layer);

    // Constant-active domain zones. The rect is in WORLD coordinates (any two
    // opposite corners) and is snapped to the covering domain grid (every domain
    // whose area intersects the rect — same convention as the camera viewport).
    // Marked domains stay in the active set (keep simulating and are never paged
    // out) regardless of camera position, and consume the shared active-set
    // capacity (generalSettings.activeDomainsMaxCount).
    // Set:      marks the domains; returns the number of NEWLY marked ones
    //           (already-marked are not counted), -1 on error (capacity exceeded —
    //           nothing applied — or not initialized).
    // Clear:    unmarks the marked domains inside the rect; returns how many.
    //           Note: the registry is a flat set (no per-zone refcount) — clearing
    //           a rect that overlaps another client zone unmarks the overlap too.
    // ClearAll: unmarks everything in the current world; returns how many.
    // GetCount: current number of marked domains (capacity budgeting).
    API_EXPORT int SimAPI_SetDomainsConstantActive(double x1, double y1, double x2, double y2);
    API_EXPORT int SimAPI_ClearDomainsConstantActive(double x1, double y1, double x2, double y2);
    API_EXPORT int SimAPI_ClearAllConstantActive();
    API_EXPORT int SimAPI_GetConstantActiveCount();

    // ------------------------------------------------------------------------
    // F5 runtime region tools. One product-wide temperature scale: all
    // temperatures below are in worldgen temperatureFactor units (the
    // per-molecule speed magnitude; a fresh fill at factor tF measures tF).
    // Tool states are NOT persisted (the scenario re-applies after Load);
    // the monitoring flag is a client preference and survives re-init.
    // ------------------------------------------------------------------------

    // Thermostat zone stamps (domain-granular), on `layer` (0=front, 1=back):
    // Add stamps EVERY domain the world-space rect intersects with {target,
    // coupling}; a later Add overwrites overlapping stamps; stamps live until
    // cleared (they follow their domain through paging). coupling = fraction of
    // the gap to target closed per update, in (0, 1]. Rescaling is
    // thermal-component-only (bulk flow is preserved) and includes rotation.
    // Returns the number of stamped/cleared domain cells, -1 on error/bad layer.
    // SimAPI_ClearThermoZones (no layer) is a GLOBAL reset — it clears every
    // layer and returns the total cleared count.
    API_EXPORT int SimAPI_AddThermoZone(double x1, double y1, double x2, double y2,
                                        float targetTemperature, float coupling, int layer);
    API_EXPORT int SimAPI_ClearThermoZones();
    API_EXPORT int SimAPI_ClearThermoZonesInRect(double x1, double y1,
                                                 double x2, double y2, int layer);

    // Thermo brush (single channel PER LAYER; latest-wins; post per frame while
    // held, active=0 clears). Same thermostat semantics as zones — frame-rate
    // independent and saturating. radius in world units, <= 75 (domain size).
    // Returns 1 on accept, 0 on invalid input / bad layer / not initialized.
    API_EXPORT int SimAPI_SetThermoBrush(int active, float cx, float cy,
                                         float radius,
                                         float targetTemperature, float coupling, int layer);

    // Force hand (single channel PER LAYER; latest-wins; strength: > 0 push,
    // < 0 pull; active=0 clears). Soft-bump profile (zero at center and rim);
    // applied every integration step (dt-consistent); the contribution rides
    // the existing acceleration/velocity clamps. radius <= 75; |strength| <=
    // ABSOLUTE_FORCE_LIMIT (sanity bound). Returns 1 on accept, 0 on invalid /
    // bad layer.
    API_EXPORT int SimAPI_SetForceHand(int active, float cx, float cy,
                                       float radius, float strength, int layer);

    // Temperature monitoring & readback. enabled=1: the per-domain temperature
    // field is measured every update over ALL active domains; thermostat
    // features force the measure pass regardless of the flag — the flag makes
    // the field available with no zones/brush. Readback is NON-BLOCKING (reads
    // the last COMPLETED update's field; typically 1-2 updates behind).
    // Monitoring is GLOBAL (layer-agnostic): the toggle applies to every layer.
    API_EXPORT int SimAPI_SetTemperatureMonitoring(int enabled);
    // Rect snapped to the domain grid; out[] row-major (w×h domains), value =
    // temperature (temperatureFactor units) or -1.0f for inactive/unmeasured
    // domains, read from `layer` (0=front, 1=back). Returns entries written
    // (w*h), or negative on error: -1 invalid args / bad layer / not
    // initialized, -2 capacity too small (need w*h), -3 nothing measured yet
    // (monitoring off and no thermostats ran on that layer).
    API_EXPORT int SimAPI_GetDomainTemperatures(double x1, double y1,
                                                double x2, double y2,
                                                float* out, int capacity, int layer);

    // Get the optimal distance between molecule centers for hexagonal packing
    // moleculeTypeId — molecule type index (0..N-1)
    // Returns the distance in angstroms, or -1.0f on error
    API_EXPORT float SimAPI_GetMoleculeSpacing(int moleculeTypeId);

    // Get the maximum fill number-density for a molecule type: the substance's
    // hex close-pack density, capped by the absolute fill ceiling FILL_DENSITY_LIMIT.
    // A fill strategy's densityFactor in (0,1] is a fraction of this value.
    // moleculeTypeId — molecule type index (0..N-1)
    // Returns molecules per unit^2, or -1.0f on error
    API_EXPORT float SimAPI_GetMaxFillDensity(int moleculeTypeId);

    // ------------------------------------------------------------------------
    // Substances catalog lifecycle (F10). The library accepts ONE valid
    // substances JSON document (schema v3) as a UTF-8 string; composing it
    // (base + user molecules) and reading files is entirely the client's job.
    // The catalog is fixed for the instance lifetime: set it BEFORE Initialize,
    // Shutdown first to set a different one. SimAPI_Load reads the save
    // folder's substances.json itself (not API surface).
    // ------------------------------------------------------------------------

    // Set the catalog for the NEXT Initialize. Pre-init only (rejected while a
    // simulation instance exists). Runs full validation internally: atomic
    // accept/reject (F10-R8); on reject returns 0 and the report text is
    // retrievable via SimAPI_GetLastError - the editor is expected to have
    // called SimAPI_ValidateSubstances already. The string is copied; the
    // caller may free it after the call. Returns 1 on success.
    API_EXPORT int SimAPI_SetSubstances(const char* json);

    // Stateless dry-run validation (F10-R2). No world required, no globals
    // touched, does not take the API mutex - callable at any time, including
    // while a simulation runs (live editor feedback). Two-call buffer pattern
    // (as SimAPI_GetSubstancesJson): buf=nullptr returns the required size
    // incl. NUL; otherwise copies up to bufSize and returns bytes written.
    // The report is a JSON document: { "valid", "violations": [ { code,
    // severity, atom|molecule, site, actual, limit, message } ], "derived":
    // [ { molecule, mass, autoMoI, effectiveMoI, boundingRadius, spacing,
    // maxFillDensity, netCharge, dipoleMoment } ] }.
    // Deliberate consequence of statelessness: there is NO cached "last
    // report" - the size call and the fill call each re-validate from scratch
    // (pure function of the input, so both calls agree by construction).
    API_EXPORT int SimAPI_ValidateSubstances(const char* json, char* buf, int bufSize);

    // Get the loaded substances JSON string
    // buf=nullptr: returns the required buffer size (including null terminator)
    // buf!=nullptr: copies up to 'size' bytes (including null terminator), returns bytes written
    API_EXPORT int SimAPI_GetSubstancesJson(char* buf, int size);

    // ------------------------------------------------------------------------
    // Reactions catalog lifecycle (F13, mirrors the substances contract).
    // ONE JSON document (version 1) referenced by substance NAMES; set
    // pre-init AFTER SimAPI_SetSubstances, fixed for the instance lifetime,
    // persisted with saves; absent/empty = feature fully dormant.
    // ------------------------------------------------------------------------

    // Set the reactions catalog for the NEXT Initialize. Pre-init only, AFTER
    // SimAPI_SetSubstances — rule names resolve against the substances document
    // AT THIS CALL, so a later successful SimAPI_SetSubstances CLEARS the
    // reactions catalog (stale name->type bindings never survive a substances
    // swap; re-set reactions afterwards). Atomic accept/reject: VALIDATION
    // rejects are recorded in SimAPI_GetLastError; the pre-init / ordering
    // rejects only log + return 0 (same convention as SimAPI_SetSubstances).
    // null / blank json = clear to the dormant empty catalog. Returns 1 on
    // success.
    API_EXPORT int SimAPI_SetReactions(const char* json);

    // Stateless dry-run validation. BOTH documents are inputs (the substance
    // names are the context) — purity preserved; callable at any time. Same
    // two-call buffer pattern as SimAPI_ValidateSubstances; the report is
    // violations-only (no derived section in v1).
    API_EXPORT int SimAPI_ValidateReactions(const char* substancesJson,
                                            const char* reactionsJson,
                                            char* buf, int bufSize);

    // Get the loaded reactions JSON (empty string when the catalog is empty).
    // Same two-call buffer pattern as SimAPI_GetSubstancesJson.
    API_EXPORT int SimAPI_GetReactionsJson(char* buf, int bufSize);

    // Sticky last error. Any SimAPI_* failure (including internal CUDA errors,
    // which no longer terminate the process) is recorded here in addition to the
    // export's failure return value. Returns the code: 0 = no error recorded,
    // > 0 = a cudaError_t value, -1 = a non-CUDA internal error. When buf is
    // provided, the human-readable message is copied (null-terminated, truncated
    // to bufSize). The state persists until SimAPI_ClearLastError or overwritten
    // by a newer error. Callable at any time (does not take the API mutex).
    API_EXPORT int  SimAPI_GetLastError(char* buf, int bufSize);
    API_EXPORT void SimAPI_ClearLastError();

    // DEBUG (LJ accel-dump harness). Owner-executed commands: each call blocks
    // until the owner thread processes it and is REJECTED (returns 0 / logs)
    // unless the simulation is Paused (call SimAPI_Pause first).
    // Call SimAPI_DebugPrepareLJ(layer) ONCE to run molecule + LJ preparation on
    // `layer` (0 = front, 1 = back) and freeze molecule indexing / BasePairLists.
    // Then call SimAPI_DebugRunLJAndDump(path) one or more times: it zeroes
    // accel, runs ONE LJ-interaction pass reusing the frozen prep OF THAT LAYER
    // (no layer arg — the layer is inherited from PrepareLJ so the pair can never
    // mix layers), and dumps per-molecule acceleration_x/y/angular of all active
    // domains to 'path' (binary). Does not advance the simulation, so repeated
    // calls compare apples-to-apples (self-variance in-process; cross-build via
    // `SimTests.exe cmp a.bin b.bin`). A bad layer on PrepareLJ is a no-op + log.
    API_EXPORT void SimAPI_DebugPrepareLJ(int layer = 0);
    API_EXPORT int  SimAPI_DebugRunLJAndDump(const char* path);

    // DEBUG (tracked-table tripwire seam; SimTests only). Owner-executed,
    // Paused only. StampTracked writes `id` into the tracked_id column of the
    // molecule nearest to world (x, y) on `layer` — the table entry appears on
    // the NEXT prep (step once). QueryTracked returns the id's table entry
    // (domainIdx/slot/epoch), the layer's freshness anchor (fresh ⇔ epoch ==
    // anchor), and — for a fresh in-set entry — the dereferenced molecule's
    // world position + its tracked_id column. Null out-pointers are skipped.
    API_EXPORT int SimAPI_DebugStampTracked(int layer, double x, double y, unsigned id);
    API_EXPORT int SimAPI_DebugQueryTracked(int layer, unsigned id,
        int* domainIdx, int* slot, unsigned* epoch, unsigned* anchor,
        double* molX, double* molY, unsigned* molTrackedId);

    // DEBUG (field/reaction numeric harnesses). Owner-executed, Paused only.
    // DumpMolecules: per active domain of `layer` (0 = front, 1 = back) — grid
    //   offset, count, then arrays position/velocity/type/orientation/
    //   angular_velocity/lambda ("LMOL" v1). This dump is LAYER-aware (the D9
    //   front-only rule covers the accel/field harness, NOT the molecule dump);
    //   a bad layer returns 0. `layer` defaults to 0 for existing callers.
    // DumpFieldAccel: the field module's cached per-unit-G acceleration per
    //   molecule of every in-rect domain of `layer` ("LFLD" v1); requires >= 1
    //   update with an active field. Returns 1 on success. `layer` defaults to 0.
    API_EXPORT int  SimAPI_DebugDumpMolecules(const char* path, int layer = 0);
    API_EXPORT int  SimAPI_DebugDumpFieldAccel(const char* path, int layer = 0);
    // Bond catalog dump ("LBND" v1: tags + mappings + live row prefix per
    // active domain). Requires a bond-enabled world; owner-executed, Paused only.
    API_EXPORT int  SimAPI_DebugDumpBonds(const char* path, int layer = 0);
    // Bond resolve dump ("LBNP" v1: own-site window indices + pack words +
    // the window ref table per domain; re-runs LJ prep + resolve first so the
    // LBNP/LBND/LMOL trio is index-aligned). Requires a bond-enabled world.
    API_EXPORT int  SimAPI_DebugDumpBondPrep(const char* path, int layer = 0);
    // Raw content-block dump ("LCNT" v1): per active domain of `layer`, sorted
    // by grid offset — the offset + the verbatim [Domain | BondCatalog?] bytes
    // (the whole persistent state). Owner-executed, Paused only.
    API_EXPORT int  SimAPI_DebugDumpContent(const char* path, int layer = 0);
    // Type palette of every active domain of `layer` ("LPAL" v1): the
    // workspace palette + the window ref list with palette slots
    // (docs/type_palette_plan.md). Owner-executed, Paused only.
    API_EXPORT int  SimAPI_DebugDumpPalette(const char* path, int layer = 0);
    // Run `count` paused refreshes synchronously (the PauseLive body:
    // view_update = Settle + Prepare + StageView, then the snapshot gather).
    // Requires the graphics step
    // (SimAPI_RegisterUnityRender, snapshot-only is enough); returns 0 when
    // headless or not Paused. The pause-invariance test (pauseinv) drives it.
    API_EXPORT int  SimAPI_DebugRefresh(int count);
    // Bond segments of the last published snapshot of `layer` ("LBSG" v1:
    // per viewed slot with segments — the domain grid + {ax, ay, bx, by,
    // packed} in that domain's frame). Requires the graphics step with
    // bondBufferSize > 0 in a bond world. Owner-executed, Paused only.
    API_EXPORT int  SimAPI_DebugDumpBondSegments(const char* path, int layer = 0);

    // DEBUG (collision plan step 3): cumulative collision event counters
    // since init — *committed = executed events (a fusion counted once at
    // its placer, a fission at its owner), *dropped = capacity losses (the
    // REACTION_DROP_CAPACITY aggregate; the test tripwire asserts 0).
    // Owner-executed, Paused only; returns 0 when the catalog is empty.
    API_EXPORT int  SimAPI_DebugGetCollisionCounters(int* committed, int* dropped);

    // DEBUG (E1 plumbing tripwire; SimTests only). Owner-executed, Paused only.
    // Overwrites the e_int column of EVERY molecule in the active domains of
    // `layer` (0 = front, 1 = back) with a deterministic nonzero pattern
    // (hash of position bits + salt). The Σ e_int conformance scenario seeds
    // once and asserts the world sum stays bit-exact across transfers/paging/
    // save-load — the field has no writers while the energy gate is off.
    // Returns the number of molecules seeded (0 = failure / empty view).
    API_EXPORT int  SimAPI_DebugSeedEInt(int layer, unsigned salt);

    // DEBUG: gate the LJInteraction launch (F11 §5.3 gravity-only ΔP/ΔL
    // measurement mode). enabled=0 skips the launch; default on. Host-side
    // launch skip only — never ship a scene with this off. Returns 1.
    API_EXPORT int  SimAPI_DebugSetLJInteraction(int enabled);

    // DEBUG (E5 fissioncal): override the thermal-fission channel constants
    // (energy design §8: p = prefactor · exp(−thresholdScale·E_diss/E_int),
    // guarded by the FIXED sufficiency check E_int >= E_diss — the guard is
    // bookkeeping, the Arrhenius slope rides the exp factor). Atomic host
    // values, applied from the next update's tick; NOT persisted (channel
    // constants — the fitted values become the energy_config defaults).
    // Rejects non-positive/non-finite inputs. Returns 1 on accept.
    API_EXPORT int  SimAPI_DebugSetThermalFission(float thresholdScale, float prefactor);

    // DEBUG (A/B measurement only): the X1 synchronized velocity frame is
    // PRODUCTION ON (an integrator-correctness fix — the mixed-time exchange
    // impulse pumps numerical heat, x33 KE/hour at beta = 0.5; killed
    // x118-129 by the sync frame). enabled=0 re-enables the pump so
    // `SimTests.exe betascan` can measure before/after — never ship a scene
    // with it off. Atomic host flag (LJInteraction pattern), not persisted.
    API_EXPORT int  SimAPI_DebugSetExchangeSyncFrame(int enabled);

    // PROTOTYPE (remedy 1, 2026-07-13): run X1/X2 INSIDE narrow iteration 0
    // (exact a(x_t) for the sync correction — targets the stale-accumulator
    // O(dt^2) residual, +8.7%/hour at beta = 0.5) instead of the update head.
    // Single-layer completion only; the K2 ordering contract is unresolved —
    // measurement use only (`betascan <upd> narrow`). Default OFF.
    API_EXPORT int  SimAPI_DebugSetExchangeNarrowPlacement(int enabled);

    // ------------------------------------------------------------------------
    // MECH OBJECTS (mech v2) — mechanical bodies: the ONLY coupling between
    // the two simulation layers, plus anchoring to the world.
    // Layer-AGNOSTIC by definition: none of these take a layer parameter. A
    // ONE-LAYER world hosts single-payload bodies (anchors, rails, drives);
    // only the INTER-LAYER parts need two layers — a back payload (the
    // coupling) and an aperture (there is nowhere to jump to). Asking for
    // either in a one-layer world is a LOUD reject (returns 0, sets the
    // sticky GetLastError), exactly like layer=1 elsewhere.
    //
    // ONE generalized body (mech v2, docs/mech_v2_design.md §3):
    //
    //     body = anchor mask {X,Y,THETA} x payload per layer x [drive] x [aperture]
    //
    //   cx, cy      the install point: the anchor of the masked degrees of
    //               freedom AND the spawn point of the payloads;
    //   theta0      initial orientation, radians (gears need a meshing phase);
    //   anchorMask  bit field: 1 = X, 2 = Y, 4 = THETA. A masked DOF is pinned
    //               to the install point forever; free DOF obey the physics;
    //   typeFront / typeBack   molecule type per layer, or -1 = NO PAYLOAD.
    //               Two payloads = the v1 twin pair: ONE body made of two
    //               glued molecules (its mass/inertia are the SUM), coupled
    //               every sub-step, bit-identical by construction. One payload
    //               = an ordinary molecule that a mask can pin;
    //   apertureD   diameter of the aperture CIRCLE centred on the body's
    //               pose; 0 = none, otherwise 0 < d <= the domain size (75).
    //               Molecules inside it probabilistically jump to the same
    //               (x, y) of the OTHER layer carrying their full state; p
    //               grows with the molecule's acceleration. Mech payloads
    //               themselves never jump.
    //
    // The v1 kinds are points of this space: axis = mask {X,Y} + twin
    // payloads; pin = mask 0 + twin payloads; static tunnel = full mask, NO
    // payloads, an aperture (the only legal matterless body).
    // Composition rules (LOUD reject otherwise): at least one payload, or an
    // aperture with the FULL mask; valid types; the footprint inside the
    // active set; the registry not full (64 bodies); two-layer world.
    // Returns the object id (> 0) or 0. Ids are never reused within a session.
    //
    // Creation statuses are OPTIMISTIC (spawn-receipt precedent): a body may
    // die later without notifying the client (a payload reacted, was capacity-
    // dropped or left an open boundary) — poll GetMechObjects to reconcile.
    // RemoveMechObject returns 1 if the id was found and removed (every
    // payload is removed with it), 0 otherwise.
    API_EXPORT int SimAPI_AddMechBody(double cx, double cy, float theta0,
                                      int anchorMask, int typeFront, int typeBack,
                                      float apertureD);
    API_EXPORT int SimAPI_RemoveMechObject(int objectId);

    // TELEMETRY SNAPSHOT (mech v2 §9) — the library is the single truth about
    // existence and pose, in WORLD coordinates; the client owns everything
    // about the screen (picking, names, UI state). Fills up to `capacity`
    // MechObjectInfo records and returns the count written (0 in a one-layer
    // world). An id that disappears from the snapshot is DEAD — that is the
    // reconcile signal, no push machinery exists. The pose is ONE update
    // stale (the async registry mirror), which is invisible at UI rates.
    // Commands take ids, never coordinates: several bodies can share a world
    // point, and a body moves between the click and the command.
    API_EXPORT int SimAPI_GetMechObjects(MechObjectInfo* buffer, int capacity);

    // MECH DRIVE (mech v2 §6) — a runtime property of an existing body, not
    // part of its identity: "switch the starter on, spin it up, switch it
    // off" needs no re-creation. ONE regulator per body, on ONE FREE degree
    // of freedom, always in generalized-velocity form:
    //     THETA: tau = gain * (target - omega)
    //     X / Y: F   = gain * (target - v)
    // It covers a starter (target > 0), a viscous brake / load (target = 0),
    // a dynamometer (the steady-state torque of an engine reads c*omega) and
    // a linear actuator; a constant force is emulated with a small gain and a
    // far target. `dof`: 1 = X, 2 = Y, 3 = THETA (0 is invalid — use Clear).
    // `target` is in molecule velocity / angular-velocity units.
    // `gain` (= c) is the regulator stiffness — the "motor power": a small c
    // sags under load (steady-state error = load / c), a large c is a stiff
    // servo. It is also the measuring scale of a dynamometer.
    // Set REPLACES an existing drive; the drive is PERSISTED (a loaded world
    // keeps spinning). Returns 1 on accept, 0 on LOUD reject: unknown or
    // condemned id, a one-layer world, non-finite args, gain <= 0, a dof the
    // body has ANCHORED, a dof the body cannot perform (zero summed mass /
    // inertia) or a gain above the stability ceiling (c*dt/Sigma must stay
    // well below the divergence point of the explicit relaxation).
    API_EXPORT int SimAPI_SetMechDrive(int objectId, int dof, float target, float gain);
    API_EXPORT int SimAPI_ClearMechDrive(int objectId);

    // MECH SPARK (docs/spark_plug_plan.md) — a spark plug as a runtime
    // property of an existing body, the drive's sibling: the body's payload
    // molecule is the material electrode. While the spark is ON, every update
    // tops up the ENERGY BUFFER of every pair-list partner of the electrode
    // (reach = the LJ list radius, 2.5*sigma_ij + guard) to the LEVEL
    // `energy`: e_int = max(e_int, energy) — an already-hot molecule is left
    // alone, nothing accumulates beyond the level. A level >= Ea/2 of the
    // target reaction guarantees ignition of a contact pair; a level below
    // c*T_lo of the housing material keeps the housing solid. Partners that
    // are frozen skin, mech payloads (buffer-inert) or still immature are
    // skipped. The deposit is booked into the meter's w_thermostat flow.
    // `energy`: catalog energy units (the units of Ea / chemical energy),
    //   quantized to the e_int grid; must be in (0, 1e6].
    // `updates`: simulated updates until auto-off (0 = burn until Clear); a
    //   pause burns nothing. Set during a drain before update N -> the spark
    //   burns in N .. N+updates-1. Set REPLACES; the spark is PERSISTED
    //   (a loaded world continues the countdown).
    // Returns 1 on accept, 0 on LOUD reject: unknown or condemned id, a body
    // without payload, a world without energy buffers (energy.enabled = 0),
    // non-finite / non-positive / over-bound energy, updates < 0.
    API_EXPORT int SimAPI_SetMechSpark(int objectId, float energy, int updates);
    API_EXPORT int SimAPI_ClearMechSpark(int objectId);

    // ------------------------------------------------------------------------
    // FEED / SINK ZONES (docs/feed_sink_zones_plan.md) — PORT DEVICES: rect
    // zones that create and remove matter while the simulation runs. They
    // replace pumps, tanks and the atmosphere by a boundary condition.
    //
    // FEED: every `period` updates each listed species is topped up to its
    // target density (molecules per world unit^2, over the zone's ACTIVE area:
    // inside the active set, outside the frozen skin). A newborn is placed at
    // a hash-drawn point of the rect that clears EVERY existing LJ site by the
    // pair's equilibrium distance 2^(1/6)*sigma_ij — a birth never sits on the
    // repulsive wall, so feeding does not heat the world. Consequences:
    //   * the reachable density is capped near half of close packing (random
    //     admission jams); a zone asked for more never gets there — watch
    //     ZoneInfo.lastDeficit, it is the telemetry of exactly that;
    //   * a feed zone is a PRESSURE REGULATOR: it stops feeding when the
    //     chamber is as dense as the zone. That is the intended behaviour;
    //   * THROUGHPUT LAW: a stream leaves the zone with n * v * h (density x
    //     directed speed x zone height) only if the zone is a STRIP thinner
    //     than a mean free path. Born deep inside a dense cloud a molecule
    //     loses its directed speed in one free path and the zone degrades to
    //     a pressure source (~ n * v_thermal * h / pi). Make feed zones thin
    //     across the flow.
    // A MIXTURE is several entries in one zone: each species is topped up
    // independently, so the ratio holds by itself. Foreign species inside the
    // rect are neither counted nor touched (they do take up room).
    // The velocity of a newborn = (velocityX, velocityY) + an isotropic
    // Gaussian part of rms `thermalSpeed` (speeds, the thermostat's scale —
    // NOT melt-window units). `bufferTemperature` is the newborn's T_buf
    // (E_buf = T_buf * heat capacity); 0 = born with an empty buffer, which
    // in an energy world then drains the kinetic energy. Newborns are single-
    // site species only (v1), are born MATURE (no intro-lambda fade: the
    // clearance rule leaves nothing to soften, and a fading ghost lets its
    // neighbours drift into it), unbonded, and (bond worlds) carry a fresh
    // bond tag. At most 64 births per zone per
    // evaluation. Births are NOT booked by the energymeter (a boundary
    // condition is a broken balance by nature).
    //
    // SINK: every `period` updates each listed species is removed down to its
    // floor density (0 = all of it); entryCount 0 = every species. With a
    // floor > 0 the choice is a position hash, so the floor holds
    // STATISTICALLY (the removed number is excess +- sqrt(excess)). A sink
    // NEVER removes: frozen-skin molecules, mech payloads, and any BONDED
    // molecule — sinks are for gases and liquids; a loose solid drifting
    // through survives by rule. Removal rides the unified death channel of
    // the same update's trailing prep.
    //
    // Evaluation happens at the END of a simulated update; a paused world
    // runs no zone work. No zones = zero launches. Zones persist in saves
    // (zones.json) and a world saved mid-run continues bit-exactly.
    //
    // Limits: 32 zones per layer, 8 entries per zone, a rect side <= 16
    // domains (1200), period in [1, 1e6].
    // Returns the zone id (> 0), or 0 on LOUD reject (sticky error): bad
    // layer, non-finite numbers, empty / inverted / oversized rect, period out
    // of range, entry count out of range, unknown or duplicated type, negative
    // density, a multi-site feed type, the summed feed density of the zones
    // sharing the area above the engine's per-area limit (0.3 molecules per
    // unit^2), bufferTemperature != 0 without energy buffers, registry full.
    API_EXPORT int SimAPI_AddFeedZone(double x1, double y1, double x2, double y2, int layer,
                                      const ZoneEntry* entries, int entryCount,
                                      float velocityX, float velocityY,
                                      float thermalSpeed, float bufferTemperature,
                                      int period);
    API_EXPORT int SimAPI_AddSinkZone(double x1, double y1, double x2, double y2, int layer,
                                      const ZoneEntry* entries, int entryCount, int period);
    // Retune a live zone (the kind's entry rules apply). 1 | 0 (loud).
    API_EXPORT int SimAPI_SetZoneEntries(int zoneId, const ZoneEntry* entries, int entryCount);
    // The valve: the cheap runtime control (an ICE switches its intake by
    // the crank angle from the host). 1 | 0 (unknown id).
    API_EXPORT int SimAPI_SetZoneEnabled(int zoneId, int enabled);
    API_EXPORT int SimAPI_RemoveZone(int zoneId);
    // Removes every zone; returns how many were removed.
    API_EXPORT int SimAPI_ClearZones();
    // Telemetry: up to `capacity` ZoneInfo records (ONE update stale — the
    // async statistics mirror); returns the count written.
    API_EXPORT int SimAPI_GetZones(ZoneInfo* buffer, int capacity);
    // Per-entry telemetry of one zone; returns the entries written (0 =
    // unknown id).
    API_EXPORT int SimAPI_GetZoneEntries(int zoneId, ZoneEntryInfo* buffer, int capacity);

    // ------------------------------------------------------------------------
    // ENERGYMETER (docs/energy_meter_design.md) — per-layer energy accounting
    // observer. Pure observer: enabling it never changes the trajectory.
    //
    // stride: 0 = disable and close the file (other args ignored); N > 0 =
    //   measure every N-th update, starting with the first update after this
    //   call. A repeated call starts a fresh file. Every record is a complete
    //   STATE snapshot (stock chemistry: reaction energy rides the e_chem
    //   column) — no measurable quantity is lost between stride ticks.
    // layers: 0 = front only, 1 = back only, 2 = front + back. In a one-layer
    //   world only 0 is valid (1/2 = LOUD reject, mech precedent).
    // path: the FULL output file path (including the name), NOT a directory;
    //   an existing file is overwritten. One file per world; the layer is a
    //   record column. Text file, all values are decimal integers (files of
    //   two identical runs match byte-for-byte); the first lines carry the
    //   schema/quanta header. Written incrementally while the meter runs;
    //   complete after SetEnergyMeter(0, ...) or Shutdown.
    // Returns 1 on success, 0 on reject (invalid args / file open failure).
    API_EXPORT int SimAPI_SetEnergyMeter(int stride, int layers, const char* path);

    // Save the current simulation state to a folder.
    // Writes substances.json + settings.json + world_N/*.spp into the folder.
    // Blocks only on the GPU snapshot (~ms); compression + file writes finish on
    // a background thread — poll SimAPI_SaveInProgress; write errors are sticky
    // (SimAPI_GetLastError). Load / a second Save / Shutdown join it internally.
    // Returns 1 on success (snapshot taken), 0 on error.
    API_EXPORT int SimAPI_Save(const char* directoryPath);

    // 1 while the background phase of the last SimAPI_Save is still writing.
    API_EXPORT int SimAPI_SaveInProgress();

    // Load a simulation from a save folder (self-contained: reads substances.json
    // and settings.json from the folder, initializes, and seeds domains).
    // Does NOT require a prior SimAPI_SetSubstances / SimAPI_Initialize.
    // Returns 1 on success, 0 on error.
    API_EXPORT int SimAPI_Load(const char* directoryPath);

#ifdef __cplusplus
}

// C++ convenience overload (tests / in-tree callers): the plain 4-arg spawn.
// NOT an export — P/Invoke sees only the 7-arg C signature above. Lives
// OUTSIDE the extern "C" block (C linkage forbids overloads).
inline int SimAPI_SpawnMolecules(const SpawnMoleculeRequest* requests, int count,
                                 SpawnResult* results, int layer) {
	return SimAPI_SpawnMolecules(requests, count, results, layer, nullptr, 0, 0);
}
#endif