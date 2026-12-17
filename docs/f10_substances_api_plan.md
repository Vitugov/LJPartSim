# F10 — Runtime-Defined Substances: API Contract & Implementation Plan

Status: PLAN (owner decisions agreed 2026-07-03/04 in the Group-3 planning session).
Covers F10 of `scenarios_group3_engine_requirements.md`. Requirement IDs (`F10-Rn`)
refer to that document. This plan supersedes the requirement text where the owner
decided otherwise (§2).

Companion plans (written next, same session): `field_module_plan.md` (F11+F12),
`f13_reactions_plan.md`. Both consume machinery introduced here (schema v2 charges,
validator service, catalog-as-string pipeline).

---

## 1. Goal

The engine side of the Molecule Editor: accept a substances catalog composed
in memory by Unity, validate it without creating a world (live feedback while
the user draws), and make the recreate loop (`Shutdown → SetSubstances →
Initialize → Spawn 50k`) fast and safe. The editor UI itself is a ParticleCraft
task, not engine.

## 2. Owner decisions (fixed; deviations from the requirements text are marked)

| # | Decision |
|---|----------|
| D1 | The library accepts ONE valid substances JSON document as a string. **Composition (base + user molecules) is entirely the client's job** — no multi-document merge in the library. *(Narrows F10-R5: "extension" happens in C#.)* |
| D2 | `SimAPI_LoadSubstances(path)` is **removed**. Unity reads files itself. No backward compatibility required. |
| D3 | Dry-run validation is a **stateless pure export** returning a machine-readable JSON report (violations + derived properties). |
| D4 | `LibraryConstants` is **not extended**. *(F10-R3 is satisfied differently: the validation report carries `actual`+`limit` per violation and per-molecule derived values; `GetMoleculeSpacing`/`GetMaxFillDensity` stay as-is.)* |
| D5 | **Schema v2**: mass moves to atoms (molecule mass = Σ site atom masses); optional per-molecule charge-site list `{q,x,y}` (consumed by F12; parsed/validated/persisted here). |
| D6 | **MoI convention (closes F10-R4 [DECIDE])**: field absent = auto-computed Σ mᵢ·rᵢ² from atom masses; `0` = rotation disabled (current behavior); `> 0` = explicit. |
| D7 | Lifecycle unchanged: no `SimAPI_Reset`, `Shutdown` keeps `cudaDeviceReset`. The recreate loop pays the full teardown for now; F10-R6 (≤ 3 s) is measured, not engineered around. (The "is deviceReset needed at all" question is parked outside F10.) |
| D8 | **Limits trade (supersedes the A3 deferral):** `PER_MOLECULE_LIMIT` 8 → **16** paid for by `molecules::TYPES_LIMIT` 128 → **64**. `lj::TYPES_LIMIT` (atom/LJ types) stays 128 — unrelated to the trade (owner). The dominant shared-memory lookups are indexed `[molecule type × site]`, so the trade is byte-neutral: fused-kernel shared usage and occupancy are untouched by design (still verified by the standard gates). 64 molecule types is ample (current catalog ~10). F10-R7's "24 sites" question stays open for the owner after the step-0 measurements. |
| D9 | v1 save folders become unreadable after the schema migration (mass moved). Accepted: existing saves/templates are regenerated; no dual-schema loader. |

### 2.1 Cross-plan ordering (Group 1)

D9 invalidates v1 save folders, and forge templates (Group-1 A1) ARE save
folders carrying a `substances.json`. To avoid regenerating every template:
**recommendation — land step 1 (schema v2 + catalog refactor) before templates
are mass-produced in T-A1**, and point the forge at the string input from the
start. If Group 1 runs first anyway, templates are regenerated after F10
(cheap — specs are deterministic, but churn). Related supersessions in
`scenarios_group1_plan.md`: §A1's `SimAPI_LoadSubstances` reference → replaced
by `SimAPI_SetSubstances` + a file-read helper; §A3 (site limit 8→16) →
absorbed by step 0 here (16 sites × 64 molecule types trade). Notes added
in that plan.

## 3. Current state (verified 2026-07-04)

- Input: `SimAPI_LoadSubstances(const char* path)` → `SubstanceCatalog::load_from_file`
  ([substance_catalog.cpp:15](../Sim/core/substances/substance_catalog.cpp)) — parse,
  validate, `build_flat_arrays()` in one method; errors via exceptions → sticky
  `GetLastError` text. Catalog is process-global (`g_catalog`), fixed for the
  instance lifetime (reload rejected while `g_sim` exists — lookups hold raw
  pointers into catalog storage).
- Validation today: duplicate **atom** names, unknown atom refs, atom/molecule
  count ≤ TYPES_LIMIT, sites ≤ PER_MOLECULE_LIMIT. NOT checked: site radius,
  σ/ε ranges, mass > 0, MoI ≥ 0, duplicate **molecule** names, zero-site molecules.
- Persistence: initializer writes the exact catalog text to the cache dir
  ([simulation_initializer.cu:256](../Sim/orchestration/init/simulation_initializer.cu));
  `Sim::save` copies it into the save folder. `SimAPI_Load` reads the folder's
  `substances.json` itself. **String input rides this path unchanged** (F10-R9 free).
- Packing helpers `packing::molecule_spacing` / `max_fill_density`
  ([molecule_packing.h](../Sim/data_set/primitives/molecule_packing.h)) are pure
  host functions of `SubstancesData` — reusable by the validator without a world.
- `SimTests/kernel.cu` calls `SimAPI_LoadSubstances("substances.json")` at ~15 sites;
  `kernel_bench.cu` once. Master catalog: `Sim/substances.json` (v1 schema,
  `"version": 1` field present but unparsed).

## 4. API surface (final)

```c
// Set the catalog for the NEXT Initialize. One UTF-8 JSON document (schema v2).
// Pre-init only (rejected while a simulation instance exists — substances are
// fixed for the instance lifetime, as today). Runs full validation internally:
// atomic accept/reject (F10-R8); on reject returns 0 and the report is
// retrievable via SimAPI_GetLastError (text) — the editor is expected to have
// called ValidateSubstances already. The string is copied; caller may free it.
API_EXPORT int SimAPI_SetSubstances(const char* json);

// Stateless dry-run validation (F10-R2). No world, no globals touched, does not
// take the API mutex — callable at any time, including while a sim runs (live
// editor feedback). Two-call buffer pattern (as SimAPI_GetSubstancesJson):
// buf=nullptr returns required size incl. NUL; otherwise copies up to bufSize.
// The report JSON format is §6. Deliberate consequence of statelessness: there
// is NO cached "last report" — the size call and the fill call each re-validate
// from scratch (pure function of the input, so both calls agree by construction;
// editor documents are small, the double parse is noise).
API_EXPORT int SimAPI_ValidateSubstances(const char* json, char* buf, int bufSize);

// REMOVED: SimAPI_LoadSubstances(const char* path)
// Unchanged: SimAPI_GetSubstancesJson, SimAPI_GetLibraryConstants,
//            SimAPI_GetMoleculeSpacing, SimAPI_GetMaxFillDensity,
//            SimAPI_Initialize/Shutdown/Save/Load, everything else.
```

`SimAPI_Load(dir)` keeps reading `substances.json` from the save folder internally
(not API surface). Save round-trip is unchanged.

## 5. Catalog schema v2

```jsonc
{
  "version": 2,                      // REQUIRED; loader rejects != 2 (catches stale v1 files)
  "atoms": [
    { "name": "CH3", "mass": 15.024,          // NEW: mass lives on the atom
      "sigma": 3.750, "epsilon": 81.47, "color": "FFA63D", "size": 3.750 }
  ],
  "molecules": [
    {
      "name": "Ethane",
      // "mass" REMOVED — derived: Σ site atom masses
      // "momentOfInertia" now OPTIONAL: absent = auto Σ mᵢ·rᵢ²; 0 = no rotation; >0 = explicit
      "color": "FF8A5B", "size": 5.29,
      "sites": [
        { "atom": "CH3", "x": -0.77, "y": 0.0 },
        { "atom": "CH3", "x":  0.77, "y": 0.0 }
      ],
      "charges": [                   // NEW, OPTIONAL (F12): charge sites, no type indirection
        { "q": -0.4, "x": -0.77, "y": 0.0 },
        { "q":  0.4, "x":  0.77, "y": 0.0 }
      ]                              // net charge != 0 allowed (ions)
    }
  ]
}
```

Acknowledged expressiveness trade of D5: two substances sharing σ/ε but
differing in mass now require two atom entries (mass is an atom property).
For the molecule editor this is the better model anyway — an atom is the
building block the user picks.

Internal type changes (`substance_types.h`):
- `AtomDef` += `float mass`.
- `MoleculeDef`: `mass` removed (derived at build time), `moment_of_inertia` →
  `std::optional<float>` (absent = auto), += `std::vector<ChargeSiteDef> charges`
  (`{float q, x, y}`).
- `MoleculeType` (flat array consumed by lookup builders) keeps its `mass` /
  `momentOfInertia` fields — resolved values are computed in `build_flat_arrays()`.
  Charge flat arrays are NOT added yet (F12 does that; the catalog just stores defs).

Migration: rewrite `Sim/substances.json` to v2 (move masses onto atoms — CH3 15.024,
CH4 16.032, Water 18.0, Solid 1000.0, etc. so current molecule masses are preserved
exactly; keep explicit `momentOfInertia` values as-is). Copy to `x64/Release` test
data. v1 saves are dead per D9.

## 6. Validator

### 6.1 Architecture

New module `Sim/core/substances/substance_validator.{h,cpp}` (register in
`Sim.vcxproj` + `.filters`, filter `core\substances`):

```
ValidationResult validate_catalog(std::string_view json);
// ValidationResult: parsed defs (on success), violations list, derived list.
```

Pure function: parse → structural checks → per-entity checks → derived
computation. `SubstanceCatalog::load_from_string` becomes: `validate_catalog` →
reject if any error-severity violation (atomic, F10-R8) → adopt parsed defs →
`build_flat_arrays()`. `load_from_file` survives only as a private helper for
`SimAPI_Load` (reads the save's file, feeds `load_from_string`).
`SimAPI_ValidateSubstances` = `validate_catalog` + report serialization; touches
no globals and takes no mutex.

Derived values reuse existing pure helpers: build a temporary `SubstancesData`
over the candidate defs and call `packing::molecule_spacing` / `max_fill_density`.

### 6.2 Violation classes (F10-R2 coverage)

| Code | Severity | Check |
|------|----------|-------|
| `MALFORMED_JSON` | error | parse failure (single violation, no location) |
| `UNSUPPORTED_VERSION` | error | `version` absent or != 2 |
| `MISSING_FIELD` / `WRONG_TYPE` | error | required field absent / wrong JSON type |
| `DUPLICATE_ATOM_NAME` | error | (extends current check) |
| `DUPLICATE_MOLECULE_NAME` | error | NEW |
| `UNKNOWN_ATOM_REF` | error | site references undeclared atom |
| `ATOM_TYPES_LIMIT` / `MOLECULE_TYPES_LIMIT` | error | atoms > `lj::TYPES_LIMIT` (128) / molecules > `molecules::TYPES_LIMIT` (64) |
| `EMPTY_CATALOG` | error | zero atoms or zero molecules in the document |
| `ZERO_SITES` | error | molecule with empty `sites` |
| `CHARGES_LIMIT` | error | charge sites > `validation::CHARGES_PER_MOLECULE_LIMIT` (16, placeholder = `PER_MOLECULE_LIMIT`; F12 firms it when building charge lookups) |
| `SITES_LIMIT` | error | sites > `PER_MOLECULE_LIMIT` |
| `SITE_RADIUS` | error | any site (LJ **or charge**) with √(x²+y²) > `RADIUS_LIMIT` (12.5 Å) |
| `SIGMA_RANGE` | error | σ ∉ [`SIGMA_MIN`, `SIGMA_MAX`] |
| `EPSILON_RANGE` | error | ε ∉ (0, `validation::EPSILON_MAX`] |
| `MASS_RANGE` | error | atom mass ∉ (0, `validation::MASS_MAX`] |
| `MOI_NEGATIVE` | error | explicit MoI < 0 |
| `CHARGE_RANGE` | error | \|q\| > `validation::CHARGE_LIMIT` |
| `NAKED_CHARGE` | **warning** | charge site farther than `validation::NAKED_CHARGE_RADIUS` from every LJ site of the molecule (Coulomb singularity not shielded by an LJ core; the pair-kernel distance cap still prevents NaNs — F12) |

New config namespace `particle_craft::core::config::validation` (new header
`Sim/core/configs/validation_config.h`): `EPSILON_MAX` (≥ Solid's 382 479 — propose
1e6), `MASS_MAX` (propose 1e6), `CHARGE_LIMIT` (placeholder until F12 calibration;
propose 10), `CHARGES_PER_MOLECULE_LIMIT` (16), `NAKED_CHARGE_RADIUS` (propose
0.5 × `SIGMA_MIN`). All owner-tunable, each with a `static_assert` and a comment
stating what breaks beyond the bound.

Range checks are written **NaN/Inf-safe**: `if (!(x >= min && x <= max)) violate;`
— a NaN fails the positive predicate and lands in the range violation, and JSON
`1e999` → inf is caught by the MAX bounds. No separate NaN violation class needed.
F10-R10 note: these ranges + the existing force/velocity clamps are the "cannot
crash via parameters" guarantee; the soak in §9 is the evidence.

### 6.3 Report format (returned by `SimAPI_ValidateSubstances`)

```jsonc
{
  "valid": false,                       // no error-severity violations
  "violations": [
    { "code": "SITE_RADIUS", "severity": "error",
      "molecule": "Star16", "site": 3,        // "atom" key for atom-level violations
      "actual": 14.2, "limit": 12.5,
      "message": "site 3 of 'Star16' lies 14.2 A from center, limit 12.5" }
  ],
  "derived": [                          // one entry per successfully parsed molecule
    { "molecule": "Star16",
      "mass": 96.0,                     // Σ atom masses
      "autoMoI": 812.4,                 // always computed, even when explicit MoI given;
                                        // Σ mᵢ·rᵢ² over LJ SITES ONLY (charge sites are massless)
      "effectiveMoI": 812.4,            // what the engine will use (resolves D6)
      "boundingRadius": 9.8,
      "spacing": 6.1,                   // == GetMoleculeSpacing
      "maxFillDensity": 0.031,          // == GetMaxFillDensity
      "netCharge": 0.0, "dipoleMoment": 1.2 }
  ]
}
```

The editor constrains its controls from `violations[].limit` + `derived` — this
is the F10-R3 channel (D4).

## 7. Implementation steps

Order = commit order; each step leaves the tree green.

0. **Limits trade (D8): sites 8→16, molecule types 128→64.**
   `lj_config.h`: `PER_MOLECULE_LIMIT = 16` (`lj::TYPES_LIMIT` untouched);
   `molecules_config.h`: `molecules::TYPES_LIMIT = 64`. Header constants →
   full Rebuild. Gates (all must hold vs the pre-change baseline):
   shmem smoke exact bytes (expected ≈ unchanged: `types × sites` product is
   constant), ptxas 0 spills / register count / blocks-per-SM unchanged,
   ncu Duration on the Water+Benzene reference scene (≥ 4 runs, averaged),
   Verlet overflow check on the densest 16-site wheel scene (tic-tac invariant,
   PARTNERS_LIMIT = 132 headroom expected to hold). While at it, record the
   same gate numbers for a hypothetical 24-site variant (types 64:
   +4 KB shared) — data for the parked F10-R7 decision, not acted on.
1. **Schema v2 + catalog refactor.**
   `substance_types.h` changes (§5); `SubstanceCatalog::load_from_string` (parse
   core takes `std::string_view`, file variant = read + delegate); per-atom mass
   summation + MoI resolution (D6) in `build_flat_arrays`; charge defs parsed and
   stored. Migrate `Sim/substances.json` to v2. All existing checks preserved.
2. **Validator module.**
   `validation_config.h`, `substance_validator.{h,cpp}` (+ vcxproj/filters), full
   violation table §6.2, derived computation §6.3, report serializer.
   `load_from_string` rewired to consume `validate_catalog` (single parse path —
   the loader and the dry-run can never disagree).
3. **API rewire.**
   `sim_api.h/.cpp`: add `SimAPI_SetSubstances` (guarded, pre-init check as
   today's LoadSubstances), add `SimAPI_ValidateSubstances` (NO mutex, no
   globals — document why next to `SimAPI_GetLastError`'s exemption), delete
   `SimAPI_LoadSubstances`. Header comment: catalog lifecycle contract.
4. **SimTests adaptation.**
   One helper in `kernel.cu` (`load_substances_file(path)`: read file →
   `SimAPI_SetSubstances`), swap ~15 call sites + `kernel_bench.cu`.
   New mode **`SimTests.exe substances`**: directed negative tests — one minimal
   bad catalog per violation class of §6.2, assert exact `code` appears; positive
   round-trip (v2 doc → Set → Initialize → GetSubstancesJson == input); derived
   sanity (autoMoI of a hand-computed 2-site molecule; spacing matches
   `SimAPI_GetMoleculeSpacing` after init).
5. **ParticleCraft companion (separate repo task).**
   Bindings: drop `LoadSubstances` import, add `SetSubstances`/`ValidateSubstances`
   (UTF-8 marshalling; two-call buffer read like existing GetSubstancesJson use);
   load flow reads StreamingAssets file via `File.ReadAllText`. Editor UI is out
   of scope here.
6. **Acceptance & measurements** (§9).

## 8. Explicitly out of scope

- **Runtime-sized lookup slots** (recorded option): today `SharedLayout` slots
  are compile-time — type-indexed tables reserve the full `TYPES_LIMIT` rows in
  shared regardless of the actual catalog (the staging copy already scales with
  `m_types_count`, only the reservation doesn't). A "runtime-sized tail slots"
  extension (type-dependent tables moved to the layout end; dynamic shared bytes
  become a launch-time function of the catalog) would let shared usage — and
  potentially blocks/SM — scale with the real type count. Trigger to revisit:
  the fused kernel's shared budget becomes the binding occupancy constraint
  (e.g. F12 charge lookups, a future types-limit raise, or chasing an extra
  block/SM on small catalogs).
- GPU consumption of charges (F12), reactions catalog (F13) — they reuse the
  validator/service pattern established here.
- Hot-swapping substances in a running world (non-goal per requirements).
- Editor UI, catalog composition UX (ParticleCraft).

## 9. Verification

1. `SimTests.exe substances` — full negative/positive matrix green (step 4).
2. Acceptance shapes as user JSON (composed onto the base catalog client-style —
   i.e. merged into one document): 16-site ring, 6-site star, 1-site heavy
   grain → spawn 50k each → soak ≥ 1 min: no CAP_OVERFLOW (77), clean log,
   sanitizer clean on one of the three.
3. **F10-R6 timing**: measured wall-clock of `Shutdown → SetSubstances →
   Initialize → spawn 50k` on the reference machine, logged in this doc's
   follow-up section. Budget ≤ 3 s (D7: includes full deviceReset cost — if the
   budget fails, the parked lifecycle question reopens).
4. Full smoke set (`shmem | saveload | playpause | constactive | genhook |
   rebuildproto | memcheck 6 300`) + self-variance bit-exactness on the standard
   Water+Benzene scene (catalog plumbing must not perturb physics).

---

## 10. Follow-up: implementation & measurements (2026-07-04)

Implemented in commits `5f2348b` (step 0), `3fbd455` (steps 1+2), `8335c38`
(steps 3+4), `02c129f` (f10accept harness). Steps 1+2 and 3+4 landed pairwise:
the step-1-only intermediate (v2 parse with inline checks) would be scaffolding
step 2 deletes, and removing the `SimAPI_LoadSubstances` export (step 3)
unlinks SimTests without its step-4 adaptation.

### Step-0 gates (baseline = master @ bbe7dac, full Rebuilds both sides)

- ptxas: identical — fused 40 reg / verlet 44 reg, 0 spills anywhere.
- shmem: `[molecule type × site]` product lookups byte-identical; per-type-only
  lookups shrank (fused 24168 → 23656 B: inverse-mass + inverse-MoI halved).
  Blocks/SM unchanged (fused is thread-limited at 3 blocks; shared only got
  smaller).
- ncu Duration (LJInteractionOperation, `SimTests.exe ncu` scene, ≥4 runs
  averaged): Water 271.1 → 269.9 µs (−0.4%), Benzene 448.7 → 444.3 µs (−1.0%)
  — within run-to-run noise. NOTE: the 1800 MHz external clock lock
  (`nvidia-smi -lgc`) needs admin, which the session did not have — both sides
  were measured under `ncu --clock-control base` instead (ncu locks the clock
  itself; self-consistent A/B, absolute ns not spec-grade).
- Verlet overflow, densest 16-site scene: Wheel16 (4×4 grid at min sigma,
  bounding radius 6.09) flow-filled at max density, flow 63.9 down, g = −1,
  90 s compression → simulation.log clean (no CAP_OVERFLOW / VERLET / OOB).
- 24-site probe (F10-R7 data, not acted on): regs/spills unchanged; shmem
  fused 25704 B (+2 KB vs 16-site), histograms 37340, scatter 21832,
  UpdateLJPositions 18436, typeLambda 7752; still 3 blocks/SM on sm_89 by
  the shared budget (75.3 KB < 100 KB) and the 48 KB launch gate holds.

### F10-R6 recreate-loop timing (§9.3)

`Shutdown → SetSubstances → Initialize → UpdateCamera + settle → spawn 50k`
wall-clock (SimTests.exe f10accept, RTX 4080 Laptop): Ring16 0.41 s,
Star6 0.55 s, HeavyGrain 0.51 s — comfortably inside the ≤ 3 s budget with
the full `cudaDeviceReset` teardown (D7 stands; the parked lifecycle
question stays parked).
