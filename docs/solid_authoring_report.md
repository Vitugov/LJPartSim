# Solid Authoring — live executor report

Plan: `docs/solid_authoring_plan.md`. Kept as work progresses; what failed — as is.

## Step 0 — code reading + checks (а)-(д)

DONE by the planning session 2026-07-28, results merged into the plan (S1–S3 and
the step-0 block). Key points: rows are packed in slot order (tail = span of the
last molecule); spawn does not write liq (birth rule of the bake);
bond_birth_guard is not touched (it catches only e_int>0); the transport death points =
three branches of 0_prepare_transfer + the arrival drop in the scatter;
there is no stale garbage in spawn slots (inductive zero tail); bond validation is
synchronous on the API, owner atomicity via host checks + preflight.

## Step 1 — birth hygiene: a tag for all spawns (S1)

Status: DONE, all gates green.

Diff:
- `Sim/physics/bond/bond_birth_tag.cuh` (NEW, + .vcxproj/.filters):
  `birth_tag` moved VERBATIM from worldgen (host+device;
  `__host__ __device__` — pure integer arithmetic, bit for bit) +
  `spawn_birth_tag(pos_bits_x, pos_bits_y, dpos, ordinal, layer)` (the same
  mixing/finalizer style) + `float_bits` (intrinsic on device /
  memcpy on host).
- `bond_lattice_fill_strategy.cu`: the local `birth_tag` → using from the shared
  header.
- `spawn_buffer.h`: plane `uint32_t* bondTag` (+stride/build; alignment
  ok — 36n bytes before it). ⚠ spawn_buffer.h is included in kernel_data_set.h →
  the edit required a FULL Rebuild.
- `spawn_molecules_kernel.cuh`: write `catalog->bond_tag[mol_idx]` under
  the gate `accessor.m_bond_off != 0` (plain worlds — zero writes); only the tag
  (liq/mappings are NOT written — step-0 (б): the zero tail is canonical, the birth-bake
  initializes the anchor, Phase W of the scatter rebuilds the mappings wholesale).
- `domain_content_editor.h/.cu`: host computation of the tag in the staging loop
  (PendingSpawn carries `dpos`); **REVISION/finding**: the editor's accessor
  was built with `make_current_domains_data(view)` with the DEFAULT
  `bond_catalog_off = 0` — the kernel gate was silent. Cure: `bond_catalog_off`
  is passed through the editor constructor from `m_content_layout.bond_off`
  (simulation_initializer.cu:138); the spawn path builds the accessor with the offset.
  (The editor's Remove path is not touched — it moves to the death channel in step 3.)
- `SimTests/scenarios/solidauth_test.{h,cu}` (NEW, + SimTests.vcxproj/
  .filters, main.cpp include+cmd+table): scene `solidauth`, sections:
  - A: worldgen UniformFill = TAGLESS background; spawn of a hex patch of 64 molecules →
    `tagged == 64` exactly (LBND), the cold birth is bondless (liq gates);
  - B: a thermo zone parks the patch on the window (target 3.0 — calibration of
    bondformation: equilibrium ≈3110·tF² vs window [26624,29952] raw) →
    bonds FORM (structural attribution: the only tagged
    matter of the world — the spawned patch).

Gates (actual):
- solidauth: **11/0 PASS** (after the offset fix; before the fix it honestly failed
  with "0 tagged of 64").
- bondstorage: **64/0 PASS** (worldgen tags bit for bit with the shared header:
  section F determinism ×2 — LMOL/LBND/LBNP byte-identical).
- bondformation: **27/0 PASS** (925 cooled updates, 224 records, NVE
  within tolerance).
- Full smoke: **21/21 PASS** (incl. the determinism triple + the cross-process
  pair — plain self-variance bit for bit; mech 226/0 — О9 scenes not touched).

Micro-details:
- spawn tag recipe: `hash(bits of the local float position, world position
  of the domain, per-domain ordinal of the batch, layer)`, 0→1 remap; collisions = an accepted
  budget (identical batches twice → identical tags).
- the editor ALWAYS computes the tag (cheap), the gate on the write is in the kernel.

## Step 2 — spawn with bonds (S2)

Status: DONE; solidauth 52/0, full smoke 21/21 PASS (mech 226/0,
bondstorage 64/0, determinism triple + cross-process pair bit for bit).
The ParticleCraft wrapper is updated (SimPlugin.cs 7-arg + SpawnStructures.gen.cs
SpawnBondRequest); C# compilation = the owner's Editor run (the usual tail).

Scene findings while debugging the gates (the SCENES were fixed, not the thresholds —
no-test-fitting):
- "birth silence" is measured at ZERO updates (the dump drives only prep —
  there is no exchange; the threshold "e_int < N" would catch an ordinary exchange with the background, not
  a formation deposit) — the threshold = EXACT zero;
- the stability section got ITS OWN quiet world (in the world of section B the zone
  thermostat heats patch-1 up to the window → tagged wanderers crawled to the bodies and
  honestly FORMED extra bonds — the mechanics worked correctly, the scene
  was dirty);
- the body strips are cleaned by RemoveMolecules BEFORE the spawn: a mature birth on top of
  a frozen-in background molecule = a full LJ hit → ruptures (auto-hex lost
  pairs). The background is tagless → zero bond planes → a pre-S3 remove is safe;
- determinism leg with exchange ON: the init gate "bond ⇒ energy" forbids
  bonds without buffers (reproducibility precedent — bondstorage F).

## Step 3 — a single death channel + obituaries + RemoveMolecules (S3)

Status: IMPLEMENTED, gates running.

Diff:
- `physics/bond/bond_obituary.cuh` (NEW): publish_obituaries (the killer
  publishes the partner tags by the OLD layout), obituary_contains
  (overflow ⇒ the whole list is ignored — deterministic soft
  degradation), obituary_lists_contain (9-neighbourhood: bond ≤2σ),
  clear-rider (runs right after prune APPLY, cut-gate — the dump path
  does not mutate). The buffer is in BondWorkspace (`obituary[2048] + count + overflow`,
  zeroed with the aux block at allocation — verified in
  domain_working_set.cu:55-58). gpu_log: BOND_OBITUARY_CAP=109.
- Consumer: `2_bond_mutual_prune` MARK, the dictionary-miss branch —
  "miss + obituary → DROP in the same update; miss without an obituary → sleep"
  (the three-outcome rule; the paging seam is not touched).
- Publication points (all death points): (1) rect-remove op; (2) mech
  ApplyRemovals (next to MECH_BONDED_REMOVAL); (3) `0_prepare_transfer` —
  THREE branches (open-boundary exit, no-receiver loss of diagonal corners —
  the cold thread-0 branch, leave-list overflow); (4) the arrival drop in the
  scatter (tags from the peer out-buffer — the rows travel with the molecule).
- `domains/content/remove_rects_operation.cuh` + `content_removals.h`
  (NEW): RemoveMolecules = PENDING RECT (cap 16/update, loud refusal) →
  the WSM Settle hook (a common point with mech ApplyRemovals: after Transfer, before
  chunk sort) sets leave_flags + publishes obituaries; the scatter
  carries the catalog away as designed. Exceptions: frozen skin (7b), mech payloads
  (tracked_id≠0 — mech matter is removed only by mech), already-leaving
  (transfer: the copy has already left). The OLD swap-with-last kernel
  (remove_molecules_kernel.cuh) is DELETED.
- Plumbing: SystemsWiring.content_removals (a stable pointer to the editor's
  POD; drain and update on the same owner thread — plain ints; the WSM
  zeroes pending after consumption; pending==0 = ZERO launches);
  the "+1 update" semantics is documented in sim_api.h (including the paused
  refresh — the pause invariant drives Settle).
- Test: solidauth sections E (auto-hex body → removal of the left half →
  IN THE SAME update: the left ones are dead, survivors do not reference dead tags,
  mirrors intact, survivor graph == the pre-cut graph minus the dead) and F
  (determinism ×2 with removal in the schedule).

**REVISION against the plan (important):** the exclusion of mech payloads from
rect removal (`tracked_id != 0 → skip`, plan line S3) is ROLLED BACK.
Smoke honestly caught: (а) the tracked-loss scene removes a TRACKED molecule
by rect and expects a stale record (failed "entry STALE after the loss"); (б) the old
kernel removed payloads, and the loss of a payload is a REGULAR path of the universal
DYING detector ("reacted / capacity-drop / flew away" — the same class).
The exclusion would have been a silent change of semantics. Rect removal again kills
everything unfrozen in the rectangle; mech itself buries the orphaned body.

Note to the acceptor: death points 3(a-c)/4 are covered by code, but there is no scene
test for them (reliably and deterministically triggering no-receiver/overflows
in a unit scene is hard); their mechanics = the same two helper calls as in the
tested points 1-2. We do not test mech-decay of a WELDED payload —
welding of mech matter becomes possible only with BondZone (S4);
the existing mech scene S (unbonded matter) stays green.

## Step 4 — BondZone (S4)

Status: DONE; solidauth 101/0, full smoke 21/21. Scene lesson: the first
seam geometry (centres ±2.5D) gave a gap 2D > √2σ — outside the formation window;
centres ±2D give a gap of exactly D (both lattices share the even-row shift).

## Step 5 — finalization

- **Sanitizer**: compute-sanitizer memcheck over the FULL solidauth
  (soak class: spawns, zones, removals, a 1000-update hold, ~2 min
  wall-clock) — **0 errors**.
- CLAUDE.md: the ring (Settle rect-removals; prune + obituaries + clear;
  the formation gate "|| zones"), the "Solid authoring" block, the API list
  (SpawnMolecules/RemoveMolecules/AddBondZone), Testing (`solidauth`;
  the note "runtime spawns are now tagged" for the bondbody note).
- The design doc and the plan — statuses IMPLEMENTED/EXECUTED with pointers to
  the revisions.

## Final block (acceptor checklist)

Status of steps: 1-5 DONE. Commits: `1111a83` (S1 tags), `02204bf` (S2
spawn with bonds), `4c31678` (S3 death channel), `b837b3d` (S4 BondZone),
finalization — this commit.

Gates (actual, last run): solidauth **101/0** (sections A-G);
full smoke **21/21 PASS** after EACH step (incl. determinism triple +
cross-process pair, mech 226/0, bondstorage 64/0 — the paging sleep is
verifiably alive); tracked 27/0 (after the rollback of the mech exclusion);
compute-sanitizer 0 errors.

Revisions against the plan (all recorded along the way):
1. The tail of the row space = MAX over spans (bondless spawns carry
   zero spans — "span of the last molecule" broke).
2. The exclusion of mech payloads from rect removal is ROLLED BACK (tracked-loss +
   old semantics: the loss of a payload = a regular DYING).
3. The obituary is published by the KILLER, not the scatter (the scatter does not distinguish
   transfer/death) — the step-0 clarification is kept.
4. Obituary overflow = deterministic degradation "the whole domain list
   is ignored" (instead of a nondeterministic truncation).

For the owner to decide / check by hand:
- **SMOKE_SET**: `solidauth` ADDED (owner's decision 2026-07-28).
  CORRECTION to an early record: "~2.5 min" was the duration of the
  SANITIZER run (×20 slowdown) — an honest measurement of the full run is
  **6.2 s** (faster than mech 40 s and reactions 15 s); nothing to cut, all
  sections run in full.
- Editor run of ParticleCraft (the usual tail): SimPlugin.cs — 7-arg SpawnMolecules +
  SpawnBondRequest + AddBondZone; C# compilation was not checked.
- There is no scene test for death points 3(a-c)/4 (no-receiver, overflows) —
  the mechanics is identical to the tested points; a separate scene if
  desired.
- Perf: ncu was not run (all new kernels are off the hot path; disabled-delta =
  zero launches by construction — pending==0/zones empty/obituaries only in
  the rare miss branches). If desired — ncu Duration of prune before/after.

Diff:
- `physics/bond/bond_zone_state.h` (NEW): BondZoneEntry {domain_idx,
  local rect} (the tunnel footprint idiom — the rect is NOT clamped, the halo
  positions of a pair-across-the-boundary are tested in the same frame) +
  BondZonesTickInput (event-updated POD).
- KernelDataSet: `bond_zone_count/entries` per layer, stamped by the WSM in
  complete_update (next to refresh_data_set_log); dump paths with designated-init
  zero them (a dump does not see zones).
- `1_bond_formation_notes`: zone override — a pair with BOTH ends in a zone
  bypasses the liq gates; an own-side refusal liq==FULL is deferred to the walker for
  zone-capable own; NON-zone pairs additionally require
  `bond_formation != 0` (a zone in a formation-off world welds ONLY its own rect).
  Maturity/window/capacity/bondable/dedup/argmin — remain in force. Booking is regular
  (welding heats the seam; δ = ½(1−liq)(U_WCA−U_bond) > 0 at r_e).
- Launch gates: the notes pass and the confirm branch of fused = `formation || zones>0`.
- ToolsController: `add_bond_zone` (limit 8 zones/layer; a rect outside the active
  area → the zone is taken back and a refusal — do not burn life in vain),
  `bond_zones_on_update` (decrement in SIMULATED updates — called from
  SimulationController next to enqueue_readback; a pause does not burn life),
  `refresh_bond_zones` (resolve rect→covered active cells → local
  rects, staging+upload), re-resolve in `on_rebuild_applied`;
  `enable_bond_zones()` only for bond worlds (init).
- Command BondZoneCommand (sync promise, ThermoZone pattern) →
  `SimAPI_AddBondZone(x1,y1,x2,y2,layer)` → covered cells | 0 + sticky.
- ParticleCraft: DllImport SimAPI_AddBondZone.
- Test: solidauth section G in a FORMATION-OFF world (all formation below is the work of
  the zone): two auto-bodies end to end, the seam not welded → a zone on the seam → cross-bonds
  appear (≤30 updates), mirrors intact, OUTSIDE the zone nothing forms
  (a world-wide assertion), welding deposits heat (Σe_int > 0); a zone refusal
  outside the active area; EXPIRY: after 30+ updates the old bodies are removed
  (S3), fresh bodies in THE SAME rect — a dead zone does not weld (incidentally
  confirms the tag collision budget: molecules reborn in the same positions
  carry the same tags — and nothing breaks).

Diff:
- `SpawnStructures.sdef`: `SpawnBondRequest {moleculeIndexA, siteOrdinalA,
  moleculeIndexB, siteOrdinalB}` (one record per bond, both halves — the
  library); `shared_structures.h`: `SPAWN_INVALID_BOND = 4`.
- `bond_wca_config.h`: `SPAWN_AUTO_BOND_BATCH_LIMIT = 4096`,
  `BOND_ZONE_UPDATES = 30` (groundwork for S4), `BOND_OBITUARY_CAPACITY = 2048`
  (groundwork for S3).
- `sim_api.h/.cpp`: export `SimAPI_SpawnMolecules(..., bonds, bondCount,
  autoBonds)` — a BREAKING signature (P/Invoke sees only the 7-arg one);
  **micro-decision**: a C++ inline overload of the old 4-arg form OUTSIDE the extern "C"
  block — ~25 existing calls in tests/mech compile without edits,
  one export.
- `Sim.cu`: synchronous bond validation at the API stage (site positions =
  the request pose + the type layout from SubstancesData, with rotation; σ_AB =
  arithmetic mean — the sigma_half convention of the machinery): indices,
  self-bond, site ordinals, bondable of both, survival window
  σ_AB² < r² ≤ 4σ_AB² (explicit) / formation window [σ_AB², 2σ_AB²] (auto),
  capacity ≤ 12/site, dedup by canonicalization (A<B) + sorting,
  mutual exclusion of explicit/auto, auto-batch cap. Any error →
  SPAWN_INVALID_BOND to all + sticky + return 0.
- `command_inbox.h` / `main_controller` / `domain_set_controller`: bonds
  travel in SpawnCommand.
- `spawn_buffer.h`: planes `bondRowOffset` (u16) + `bondSiteCount` (u8);
  POD `SpawnBondRecord {partner_tag, v, site, partner_ord}` (the host builds 2
  per bond, sorting (v, site, tag) = canonical row order).
- `spawn_molecules_kernel.cuh`: parameter `mature` (a bond batch is born
  mature — `lambda_t{}` = index 1.0, the invariant "bonded ⇒ mature" is intact);
  NEW kernel `spawn_bond_preflight_kernel` (block/domain: pool cap + rows cap;
  **revision against the plan**: the tail of the row space = MAX over all
  spans, not the span of the last molecule — bondless spawns from the previous
  scatter carry {0,0} and would have broken "the last one"); NEW kernel
  `spawn_bonds_kernel` (block/domain, thread-0 serially: mol_to_sites/
  site_to_mol/partner rows of the OLD layout — the scatter of the next prep
  carries them away as designed).
- `domain_content_editor`: atomicity of a bond batch (host refusals
  OOB/skin → whole refusal; preflight with synchronous readback on the
  owner thread → refusal BEFORE any writes), a non-bond world → refusal; row
  allocation = per-domain prefix over ordinals; the λ-latch for mature batches is not
  raised; ctor receives `type_site_counts` from the initializer.
- ParticleCraft: `SimPlugin.cs` (7-arg DllImport + wrapper with bonds/autoBonds),
  `SpawnStructures.gen.cs` + `SpawnBondRequest`.
- Test: solidauth sections C (reject matrix ×7; chain of 8 with explicit bonds —
  the graph is COMPARED to the request via tag pairs; auto-hex 6×6 — the graph equals
  the window's own sweep; maturity λ_raw==0; birth silence of e_int;
  endurance of 1000 cold updates) and D (determinism ×2 without exchange,
  LMOL+LBND byte for byte).
