# QA Infrastructure & Determinism — Implementation Plan

Status: APPROVED by owner (planning session 2026-07-07). Hand-off document for the
implementer. Phases are strictly ordered: each phase's acceptance gate must be
green before the next phase starts. Commit granularity is per-step (P0.1, P0.2,
…) unless a step says otherwise.

**ASSIGNMENT SCOPE (what the implementer delivers now):**
- Phase P0 (full) — test infrastructure restructure;
- Phase D (full) — determinism for molecules + LJ, per
  `docs/determinism_chunk_sort_design.md` (APPROVED, normative);
- Phase G (REDUCED — see the phase header): the golden / saveload-equivalence
  INFRASTRUCTURE plus a minimal set of instances proving (a) the
  infrastructure works and (b) the molecules+LJ pipeline is deterministic.
  No broad golden coverage.
- Phases F, R, N, X are OUT of this assignment (they stay in the document as
  future context; do not implement any part of them).

## 0a. Execution protocol (autonomous mode)

1. **Question window.** After reading this plan and the design doc, the
   implementer may ask the owner any questions. The owner's command
   **"Let's go"** closes the window and starts autonomous execution — from
   that point NO questions or confirmations are possible: every decision is
   the implementer's to make and to document.
2. **When something does not work as specified**, in this order:
   a. try the documented fallbacks (e.g. design-doc §3.2);
   b. if the requirement still cannot be met as written, the implementer MAY
      revise the requirement themselves — choosing the closest achievable
      variant that preserves the step's intent (for a gate: the strongest
      achievable check; for a mechanism: the same contract with a different
      implementation). Every revision is recorded in the progress report
      (what was required → what was done → why → consequences);
   c. if the unachievable part does NOT block subsequent steps, it may be
      DEFERRED: put it on the deferred-items ledger in the progress report
      and return to it at the end of the assignment. A deferred item is not
      a dropped item — at the end it is either done or explicitly handed to
      the owner in the report with the reason.
   Rules elsewhere in this plan that say "stop and report to the owner"
   (e.g. the D1 NCU budget) are re-read under this protocol as: exhaust the
   fallbacks, then take the best available decision and FLAG it prominently
   in the progress report for acceptance review.
3. **Progress report** — `docs/qa_determinism_progress.md`, created at start,
   kept CURRENT throughout (updated at least at every step boundary, plus at
   every fork). It is written for the acceptance reviewer and contains:
   - per-step log: status, what was done, commits, gate results with the
     actual numbers (NCU medians, determinism cmp outcomes, smoke tables);
   - every fork taken: alternatives considered, choice, reason;
   - every requirement revision per rule 2b, prominently marked;
   - the deferred-items ledger (rule 2c) with per-item status;
   - a final "for the acceptor" section: what to verify, known limitations,
     anything that needs an owner decision after the fact.
4. The report is a working document — append and correct as reality unfolds;
   do not rewrite history (strike through, don't delete, when a recorded
   decision is later reversed).

---

## 0. Ground rules (read first, they are non-negotiable)

1. **Build**: use the VS2022 MSBuild explicitly
   (`C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe`),
   build the **.sln**, x64 Release. Do NOT use `vswhere -latest` (returns VS18,
   which lacks the CUDA 13.1 build customizations). Do NOT `/t:Rebuild` by default.
2. **Stale-kernel trap**: ANY `.cuh`/header edit → bump LastWriteTime of the
   instantiating `.cu` files BEFORE building (usually
   `Sim/physics/world_simulation_manager.cu` + `SimTests/kernel.cu` /
   the relevant `SimTests/*_test.cu`). Verify recompilation via `ptxas -v`
   lines in the build log. Skipping this ships stale kernels silently.
3. **New files**: register in the owning `.vcxproj` AND `.vcxproj.filters`
   (filters mirror physical directories; new directory ⇒ new `<Filter>` with a
   fresh GUID). A file not registered is not compiled.
4. **Git**: direct commits to `master`. No attribution trailers
   (no `Co-Authored-By`). One step = one commit unless stated otherwise.
5. **Kernel performance claims**: ONLY via NCU `gpu__time_duration.sum`,
   ≥4 runs per kernel, compare medians. Wall-clock is not a kernel perf argument.
6. **Existing command names are FROZEN** (`saveload`, `memcheck`, `thermo`, …):
   docs and project memory reference them. New commands may be added freely.
7. **Determinism scope** (target state, goes into CLAUDE.md at D3): bit-exact
   reproducibility for the SAME binary on the SAME GPU architecture under a
   FIXED command schedule (sequence of make_step / camera / zone / settings).
   Cross-arch / cross-compiler reproducibility is explicitly out of scope.

---

## Phase P0 — Test infrastructure restructure

Objective: turn `SimTests` from a 2 676-line monolith + folder of siblings into
a structured suite with a dispatcher, shared harness, one-scenario-per-file
layout, a `smoke` aggregator, and clean artifact handling.

### P0.1 — Split SimTests into dispatcher / harness / common / scenarios / bench

**Pure code motion. No logic changes in this commit.** Behavior of every
existing command must be byte-for-byte identical (same stdout is not required,
same pass/fail semantics and side effects are).

New layout:

```
SimTests/
  main.cpp                 — command table + dispatch + help (NEW, ClCompile)
  harness.h                — added in P0.2; create empty placeholder now
  common/
    worldgen_json.h        — moved as-is
    dump_formats.h         — moved as-is
    scenario_utils.h/.cu   — shared helpers extracted from kernel.cu:
                             init/shutdown wrappers, camera helpers,
                             make_zone-style poll-without-tick activation
                             (currently duplicated in reactions_test.cu),
                             accel-dump load/compare (loadAccelDump + cmp core)
  scenarios/
    stress_test.cu         — RunStressTest, RunCompressionStress, corner
    saveload_test.cu       — RunSaveLoadRoundTrip
    playpause_test.cu
    constactive_test.cu
    thermo_test.cu
    gravity_smoke_test.cu  — the F6 `gravity` command (not gravity_test.cu, which is F11)
    q16_test.cu (or .cpp — it is host-only)
    memcheck_test.cu       — RunMemcheckScenario
    ljfuse_test.cu         — RunLJFuseValidation (see note below)
    genhook_test.cu        — the genhook_test namespace
    rebuildproto_test.cpp  — host-only, no CUDA needed
    fields_test.cu / gravity_test.cu / coulomb_test.cu / reactions_test.cu /
    openworld_test.cu / twolayer_test.cu / substances_test.cpp — moved as-is
  bench/
    kernel_bench.cu/.h     — moved as-is
    throughput_bench.cu    — ncu, ncufull, time, ncugather, bench scenarios
```

Also in this commit:
- **Delete the dead code** in kernel.cu after the final `return 0` (the
  "legacy scenarios below are unreachable" block, ~120 lines). It is in git
  history.
- `main.cpp` dispatch table:
  ```cpp
  struct Command {
      const char* name;        // e.g. "saveload"
      const char* args_help;   // e.g. "[soakSecs=60]"
      const char* summary;     // one line
      int (*fn)(int argc, char** argv);  // argv shifted so argv[1] = first arg
  };
  ```
  Help text is generated from this table — a command cannot exist without a
  help line.
- **No-arg behavior change (owner-sanctioned)**: `SimTests.exe` with no
  arguments prints the command list and exits 0. The old no-arg behavior
  (LJ fuse validation) becomes the explicit command `ljfuse`.
- Update `SimTests.vcxproj` + `.filters` for every moved/new file (new
  `common/`, `scenarios/`, `bench/` filters with fresh GUIDs). `kernel.cu`
  disappears; make sure nothing else references it.

Acceptance: solution builds; every pre-existing command runs with unchanged
pass/fail behavior; `SimTests.exe` prints help; `SimTests.exe cmp a b` still
works (it is used by external docs/workflows).

### P0.2 — Minimal shared harness

`SimTests/harness.h`, header-only, host-only:

```cpp
// CHECK(cond, "msg")      — records failure, prints "[FAIL] msg", continues
// REQUIRE(cond, "msg")    — like CHECK but returns from the test fn on failure
// SECTION("name")         — prints a section header
// harness::summary()      — prints "N passed / M failed", returns exit code (0/1)
```

Retrofit policy: adopt the harness ONLY where it is a mechanical replacement of
an existing `ok &= (…) || (std::cerr …)` pattern. Do not rewrite test logic.
New tests (Phase D onward) must use it.

Acceptance: at least `rebuildproto` and one scenario file converted as a
demonstration; their pass/fail behavior unchanged.

### P0.3 — `smoke` aggregator command

`SimTests.exe smoke` runs the documented smoke set **as child processes of
itself** (isolation: a crash in one test must not kill the runner; use
`std::system` or `CreateProcess` with the own exe path):

```
shmem | saveload | playpause | constactive | genhook | rebuildproto | memcheck 6 300
```

- Prints a final table: command, PASS/FAIL, wall time, exit code.
- Runner exit code: 0 iff all children returned 0.
- The set lives in ONE place (a table in main.cpp next to the Command table) —
  Phase D3 appends to it.

Acceptance: `SimTests.exe smoke` from `x64\Release` runs the full set and
aggregates correctly (verify by forcing one child to fail, e.g. bad arg).

### P0.4 — Test artifacts out of the repo root

- All dumps/saves produced by tests go to `test_out/` under the CWD
  (created on startup by the harness; tests build paths via a
  `harness::out_path("zone_poll.bin")` helper).
- Affected: `zone_poll.bin`, `react_*.bin`, `coul*.bin`, `test_save*`
  directories, per-test logs. `cmp` keeps taking explicit user paths.
- Add `test_out/` to `.gitignore`. Delete the stale untracked litter at the
  repo root (`*.bin` from old runs) and in `SimTests/` (`simulation*.log`,
  `test_log.txt`, `simulation_test.txt`).

Acceptance: after a full `smoke` run, `git status` shows no new untracked
files outside `test_out/`.

### P0.5 — Documentation sync

Update CLAUDE.md Testing section: new layout, `smoke` command, `ljfuse`,
no-arg = help. One commit.

---

## Phase D — Determinism (molecules + LJ pipeline)

Design summary (all decisions below are owner-approved; do not re-litigate):

- **D1**: canonical in-chunk ordering of molecules and LJ sites — sort by
  STATE BITS, not by arrival order. Rationale: identical state tuples are
  physically interchangeable, so a comparator over state bits gives a
  canonical layout regardless of racy transfer-arrival order; the transfer
  chain itself is NOT modified.
- **D2**: acceleration accumulation moves from `float atomicAdd` to **int32
  fixed-point** with per-contribution magnitude clamp. In-register float sums
  in the hot loop stay (their order is fixed by D1); clamp+encode happens once
  per molecule-representative.
- **Sanctioned physics change** (record in code comment at the encode site):
  clamping PARTIAL sums (per representative) instead of only the full sum
  changes results only when a single molecule receives multiple individually
  saturated (>MAX_ACCELERATION_PER_STEP) contributions — a regime the config
  itself documents as "stable, but physically meaningless". Owner accepts this.
- Out of scope for Phase D: Coulomb/fields/reactions determinization — DEFERRED
  wholesale to Phase F (owner does Coulomb by the same scheme; fields/reactions
  audited later). Phase D touches those pipelines ONLY where the shared
  accumulator type flip forces a mechanical, behavior-preserving conversion
  (see D2). The determinism GUARANTEE therefore initially covers the plain
  pipeline only: all host-gated features (thermostat/fields/coulomb/reactions)
  dormant — which per the pipeline design launches zero kernels and is
  bit-exact with the plain path. All determinism gate scenes keep them OFF.
  Also out of scope: overflow paths (see D1 note), record/replay.

### D0 — `determinism` test command (lands BEFORE the fixes; expected to FAIL)

New scenario `scenarios/determinism_test.cu`, command:

```
SimTests.exe determinism [updates=200] [mode=full|layout]
SimTests.exe determinism dump <path> [updates=200]   — for cross-process cmp
```

Scenario (deterministic schedule — copy the patterns, they exist already):
1. `SimAPI_SetSubstances` with a fixed inline catalog (reuse the style of
   `REACT_SUBSTANCES` in reactions_test.cu; include at least one multi-site
   substance so torque paths are exercised).
2. `SimAPI_Initialize` with a fixed worldgen (FlowFill or Uniform, fixed seed),
   paused owner loop (playpause pattern — never free-running).
3. Fixed camera + `SimAPI_SetDomainsConstantActive` zone; activate via the
   poll-without-tick pattern (make_zone in reactions_test.cu — move it to
   `common/scenario_utils` in P0.1). No make_step until the active count is
   reached: this fixes the activation schedule.
4. `mode=layout`: dump molecules (`SimAPI_DebugDumpMolecules`) immediately —
   zero integration steps.
   `mode=full`: `updates` × make_step (stepped, paused), then dump.
5. Full shutdown, repeat 1–4 in the SAME process, byte-compare the two dumps.
6. `dump <path>` variant: steps 1–4 once, writes the dump, exits — the smoke
   runner invokes the exe twice and compares for the cross-process check.

Comparator (in `common/`): domains matched by grid offset; per domain compare
counts, then `memcmp` each array (pos/vel/type/orient/angvel/lambda — the LMOL
payload). Report: first differing domain offset, per-array first differing
index, total mismatch count. NOTE: exact byte compare is only meaningful once
D1 lands (canonical order); until then the command reports DIVERGED — that is
the point of landing it first.

Acceptance D0: command builds and runs both modes; `mode=full` currently
reports DIVERGED (document the observed numbers in the commit message —
this is the baseline).

### D1 — Canonical layout

**The kernel-level design lives in `docs/determinism_chunk_sort_design.md`**
(rank-then-scatter for molecules; in-kernel post-sort of shared segments for
LJ sites; reusable `segment_sort.cuh` helper). That document is normative for
D1 once the owner approves it; the summary below is the contract only.

**Part A — molecules chunk sort.** Replace the atomic slot draw in
`1_scatter_molecules_by_chunks_operation.cuh:95` with a precomputed
`dest[old_idx]` produced by a new rank op (histogram → **rank** → scatter):
within every chunk, survivors ordered by primary key
`k0 = pos.raw32 | vel.x.top16 | vel.y.top16`, ties by full lexicographic state
compare (vel full, orient, angvel, type, λ), final ties (bit-identical
molecules) — any order (physically interchangeable). New `.cuh` files follow
the numeric prefix convention + vcxproj registration.

**Part B — LJ site scatter.** Keep the existing kernel structure of
`3_build_lj_scatter_operation.cuh` (racy shared-cursor reservation) and add a
stage 1.5: in-place sort of each chunk's segment of `sh_mol_refs` /
`sh_chunk_idx` in SHARED memory by extracted `(domain_dir, mol_idx, lj_id)`,
before the STAGE 2 copy-out. Zero extra global traffic; preserves (and
strengthens) the Task-B contiguity the fused force kernel relies on. The
capacity-drop rule under OVERFLOW stays nondeterministic — covered by the
declared scope (determinism guaranteed for non-overflowing runs).

**Part C — audit, no code expected.** Verify (and note in the commit message)
that the remaining layout producers are order-deterministic given A+B:
`BuildMolWindowRefs` (windows composed in fixed neighbor order),
`BuildVerletList` (no atomics — verified 2026-07-07), histograms/offsets
(integer, commutative). Known exclusions (do NOT fix now, they are declared
out of determinism scope until further notice): transfer receiver cap
(`2_transfer_molecules_operation.cuh:59/:78`) and leaves cap
(`0_collect_leaving_molecules_operation.cuh:66`) under OVERFLOW conditions —
overflow already means physics loss; determinism is guaranteed only for
non-overflowing runs.

Gates for D1 (all must pass):
1. `determinism layout` (D0 mode) — bit-exact PASS (layout is now canonical;
   no integration involved).
2. Existing in-process self-variance: `SimAPI_DebugPrepareLJ` once +
   `SimAPI_DebugRunLJAndDump` twice + `cmp` — still bit-exact.
3. `smoke` green.
4. NCU: median `gpu__time_duration.sum` over ≥4 runs. Owner-set budget
   (**+50% per affected side**):
   `Duration(rank op) + Duration(new scatter)` ≤ 1.5 × old
   `ScatterMoleculesByChunks` (histogram additions count here too), and
   `Duration(new BuildLJScatter)` ≤ 1.5 × old `BuildLJScatter`.
   If exceeded, stop and report to the owner with numbers — do not silently
   accept (the design doc lists the fallback for the LJ side).
5. `determinism full` — still expected DIVERGED (float atomics remain).
   Confirm divergence is now confined to accel-dependent state (velocities
   diverge, layout matches at update 0).

Commit split: A, then B (each with its gates), C notes go into B's message.

### D2 — int32 fixed-point acceleration accumulation

Constants (add to `core/configs/physics_config.h`):

```cpp
// Fixed-point acceleration accumulators (determinism D2, owner-approved
// 2026-07-07). One clamped contribution spans ±2^27; int32 holds 16 of them.
static constexpr int   ACCEL_FIXED_BITS   = 27;
static constexpr float ACCEL_FIXED_SCALE      = float(1 << ACCEL_FIXED_BITS) / MAX_ACCELERATION_PER_STEP;
static constexpr float ACCEL_FIXED_INV_SCALE  = MAX_ACCELERATION_PER_STEP / float(1 << ACCEL_FIXED_BITS);
static constexpr float ANG_ACCEL_FIXED_SCALE     = float(1 << ACCEL_FIXED_BITS) / molecules::ANGULAR_ACCELERATION_LIMIT;
static constexpr float ANG_ACCEL_FIXED_INV_SCALE = molecules::ANGULAR_ACCELERATION_LIMIT / float(1 << ACCEL_FIXED_BITS);
static_assert(/* headroom */ (1u << (31 - ACCEL_FIXED_BITS)) >= 16, "≥16 contributions must fit");
```

Type change in `data_set/structures/domain.h`: `acceleration_x/y` and
`angular_acceleration` become `int32_t` (same 4-byte footprint — no interop,
transfer, or save-format impact; `copy_from` copies bitwise as before).
Consider a `using accel_accum_t = int32_t;` alias with a comment pointing
here.

Encode helper (put next to `clamp_acceleration` in
`physics/helpers/acceleration_helpers.cuh`):

```cpp
// Clamp the partial-sum VECTOR by magnitude (preserves direction — the
// owner-sanctioned invariant), then encode to fixed point, round-to-nearest.
__device__ __forceinline__ int2  encode_accel(float2 a);   // clamp |a| to MAX_ACCELERATION_PER_STEP, __float2int_rn(a * ACCEL_FIXED_SCALE)
__device__ __forceinline__ int   encode_ang_accel(float t); // clamp ±ANGULAR_ACCELERATION_LIMIT, __float2int_rn(t * ANG_ACCEL_FIXED_SCALE)
__device__ __forceinline__ float2 decode_accel(int2 q);     // q * ACCEL_FIXED_INV_SCALE
__device__ __forceinline__ float  decode_ang_accel(int q);
```

**All writer/reader sites convert in ONE commit** (the array type flip makes
this atomic by construction — it will not compile half-done). IMPORTANT
scoping note: for the deferred pipelines (coulomb/fields/force-hand) this
conversion is MECHANICAL and behavior-preserving at their sites — same
contribution values, now encoded through the shared helpers. It is NOT their
determinization (their internal float atomics / compaction races remain and
are catalogued in Phase F). Do not attempt to fix those internals in D2.
Inventory (verified 2026-07-07; re-grep `acceleration_x\[` +
`angular_acceleration` before starting in case the tree moved):

| Site | Change |
|---|---|
| `lj/integration/lj_interaction_operation.cuh:317-321` | representative: build `float2(sum_fx*inv_mass, sum_fy*inv_mass)` → `encode_accel` → `atomicAdd(int)`; torque → `encode_ang_accel` → `atomicAdd(int)` |
| `tools/force_hand_operation.cuh:84-85` | exclusive per-molecule writer: `+= encode` (plain int add of its own clamped contribution) |
| `fields/fields_apply_phase.cuh:54-55` | same as force_hand |
| `fields/coulomb/coulomb_pair.cuh:68-69, 153-154, 165` | mechanical conversion to keep the build green; the fine-grained Coulomb determinization itself is the OWNER's follow-up (Phase F) |
| `molecules/integration/molecules_integration_operation.cuh:109-110` | decode before use; the existing full-sum `clamp_acceleration` / angular clamp stay — they absorb the ≤16-contribution overshoot |
| Zero-writers: `molecules_integration_operation.cuh:170-171`, `molecules_cleaning_operation.cuh:52-53`, `reaction_execute.cuh:64-65`, `spawn_molecules_kernel.cuh:71-72`, both worldgen fillers, `world_simulation_manager.cu:56-57` (+ the angular counterparts at each site) | `0.0f` → `0` |
| `SimAPI_DebugRunLJAndDump` writer path (sim_api.cpp:687→WSM) | decode int→float before writing the dump (keeps the dump format and `cmp` unchanged; decoded floats are exact images of the ints) |

Verify while converting (cheap asserts / notes, no design work):
- After save/load, molecules-prep Cleaning zeroes accumulators before any
  integration reads them (stale bits from a pre-D2 save are then harmless).
- Frozen-skin semantics at `molecules_integration_operation.cuh:166-171`
  unchanged (zero-after-read still zeroes).

Gates for D2 (all must pass):
1. `determinism full` (in-process re-init, 200 updates) — bit-exact PASS.
2. Cross-process: `determinism dump a.bin` + `determinism dump b.bin` in two
   separate processes → `cmp` bit-exact PASS. **This is the headline gate.**
3. In-process self-variance (PrepareLJ + RunLJAndDump ×2 + cmp) — PASS.
4. `smoke` green; `thermo`, `openworld`, `twolayer` scene invariants green
   (energy bands unchanged — quantization must be invisible at scene level).
5. NCU: LJInteraction Duration within noise (±2σ, ≥4 runs) vs pre-D2.
6. `time 5` end-to-end within noise.

### D3 — Lock it in

1. Append to the smoke set: `determinism layout` + `determinism full 50` +
   the cross-process pair (runner spawns two children + cmp). Keep the added
   wall time under ~1 min.
2. CLAUDE.md, new subsection "Determinism invariants" under Testing:
   - cross-process bit-exact cmp is now VALID (same binary + same GPU + fixed
     command schedule); the old prohibition text is replaced, the historical
     note about chunk-sort atomics is updated to point at D1;
   - rules for future code: no float atomics into simulation state; no
     arrival-order compactions in layout paths (canonical order or scan);
     new writers into the acceleration accumulators use the encode helpers;
     any kernel touching layout or accumulation must keep the determinism
     smoke green.
3. Project memory update (owner note or session): determinism landed, scope,
   gate names.
4. CLAUDE.md scope statement must be explicit: the guarantee covers the PLAIN
   pipeline (gated features dormant); enabling thermostat/fields/coulomb/
   reactions currently voids it — see Phase F for the per-module path in.

---

## Phase F — DEFERRED (out of this assignment): fields / Coulomb / reactions determinization

Not scheduled. This section exists so that (a) nothing in Phases D/G silently
assumes these modules are deterministic, and (b) when a module's turn comes,
the work is a checklist, not a research project. All mechanisms it needs are
delivered earlier: the encode/decode helpers (D2), the reusable
`segment_sort.cuh` (D1), the determinism gate + bisect tooling (D0/G3).

Per-module race inventory (verified by grep 2026-07-07; re-verify before
starting a module):

| Module | Site | Race | Fix pattern (all patterns already exist in the codebase after D1/D2) |
|---|---|---|---|
| Thermostat | `tools/thermostat_apply.cuh:192-197` | float `atomicAdd` into 6 brush accumulators → scale factor varies in last bits | int64 or int32 fixed-point accumulators (same encode approach as D2; pick scale from the accumulated quantity's bound) |
| Fields (gravity) | `fields/grid/field_splat.cuh:72` | float `atomicAdd` mass into grid cells | fixed-point grid cells (scale from mass bound × cell occupancy) |
| Fields (gravity) | `fields/gravity/gravity_domain_com.cuh:80-82` | float shared-mem atomics for quarter-domain COM | fixed-point shared accumulators, or ordered warp reduction |
| Coulomb | `fields/coulomb/coulomb_grid.cuh:58` | float `atomicAdd` charge into grid | same as field_splat |
| Coulomb | `fields/coulomb/coulomb_charge_sites.cuh:143,155` | atomic-cursor compaction → charge-window order racy → register-sum order in the pair kernel varies | canonical compaction via `segment_sort.cuh` (sort window by (dir, mol_idx, site)) — same recipe as D1 Part B |
| Coulomb | `fields/coulomb/coulomb_pair.cuh` internals | iteration/accumulation order over the charge window | fixed by the compaction fix above + D2 encode at the write sites (already mechanical-converted) |
| Reactions | `physics/reactions/*` | DESIGNED deterministic (position-bit identity hashes, serial per-domain executor, CPU-ordinal spawn slots) | AUDIT only: propose-phase argmin tie-breaks and executor input order; expected small or zero code |
| Mech (tunnel/axis/pin, 2026-07-08) | `physics/mech/*` | DESIGNED near-deterministic in-process (int accumulator sums in AccelExchange, sorted serial per-domain-pair T2 commit, position-bit hash draws, min-slot rebind); NOT certified: T1 proposal append + protected/removal-list appends use atomic cursors (order racy, consumers sort or are order-free — audit) | AUDIT: verify every atomic-cursor consumer is order-independent; add a `determinism full --with mech` variant. Active mech objects void the plain-pipeline guarantee like every gated feature |

Module bring-up procedure (same for each): enable exactly ONE module in the
`determinism full` scene → gate must PASS → add a `determinism full --with
<module>` variant to the smoke/nightly matrix. Reactions likely first (audit
only), Coulomb per the owner's own plan, fields last.

---

## Phase G — Determinism dividends (golden gates) — REDUCED SCOPE

Owner directive for this assignment: build the INFRASTRUCTURE and prove it
works with a minimal set of instances; broad golden coverage is explicitly
NOT wanted yet. "Done" for G = the mechanisms exist, are documented, and each
has run green at least once on a real scene.

### G1 — Golden scenario infrastructure

- Commands: `golden record <name>` / `golden check <name>`. A golden = the
  `determinism dump` of a named scenario at fixed update count.
- Storage: `SimTests/goldens/<name>.bin.lz4` (lz4 is already linked into
  SimTests). Register the folder in git; a dump is a few MB → compressed is
  acceptable to commit.
- Instances: **exactly ONE committed golden** — the D0 mixed-substance LJ
  scene, 200 updates. Its purpose is to prove the record/check/regenerate
  cycle works end-to-end, not to guard physics broadly. More scenes are an
  owner decision later.
- Regeneration policy (add to CLAUDE.md): a golden may only be regenerated by
  a commit whose message explains WHY the physics changed; `golden check`
  failing without such an explanation is a regression, full stop.
- Do NOT add `golden check` to `smoke` — it stays a manually/nightly-run
  command for now (nightly itself is out of this assignment).

### G2 — Save/load bit-equivalence (single verification run)

New command `saveloadeq [n1=100] [n2=100]`: init D0 scene → n1 updates →
`SimAPI_Save` (wait for completion, pattern exists in saveload test) →
n2 updates → dump A. Then: fresh init → `SimAPI_Load` of that save → n2
updates → dump B. Gate: A == B bit-exact. This proves a saved world resumes
exactly, not just "loads without crashing".
Assignment scope: implement the command, run it once, record the result in
the progress report. Do not wire it into smoke/nightly.

### G3 — Divergence bisect mode — OPTIONAL

`determinism bisect [updates] [every=10]`: both runs dump every K updates to
`test_out/`, comparator reports the FIRST diverging checkpoint and which
array diverged. Implement only if it falls out cheaply from the D0
comparator work OR if it is needed in practice to debug a D1/D2 gate failure
(in which case it pays for itself). Otherwise put it on the deferred ledger.

---

## Phase R — Record/replay (design-gated) — OUT OF THIS ASSIGNMENT

Goal: journal the owner-thread command stream (make_step, camera, zone,
settings, spawn/remove edits) with update indices; replay it headlessly →
any rare crash from a long interactive session becomes reproducible.

**Do not implement directly.** First deliverable: a 1–2 page design note
(`docs/record_replay_design.md`) covering the journal format, where the tap
goes in the inbox/owner-loop (it must capture the POST-drain_all order — the
order actually applied, not the enqueue order), and replay entry point.
Owner reviews the note before implementation. Reason: this touches the
decouple/inbox architecture, which has open follow-ups (D2 async sync).

---

## Phase N — Nightly + perf baselines — OUT OF THIS ASSIGNMENT

### N1 — `nightly.ps1` at repo root

Sequence (each item logged with status + wall time into
`test_out/nightly_<date>.log`, script exit code aggregates):
1. Incremental Release build (rule 1/2 above).
2. `SimTests.exe smoke`
3. Host-race repetition block: `playpause` ×20, `saveload` ×20 — this is the
   flake detector for host-side races (GPU-side races are now caught by the
   determinism gate instead).
4. `determinism full 200` ×5.
5. `golden check` (all committed goldens), `saveloadeq`.
6. Soaks: `thermo 60`, `openworld 60`, `twolayer 60`, `combust`.
7. `compute-sanitizer --tool memcheck SimTests.exe memcheck 6 500`.

### N2 — Perf baseline gate

- `SimTests/perf_baseline.json` (committed): median NCU Duration for the
  kernel list (LJInteraction, BuildVerletList, ScatterMoleculesByChunks +
  D1 sort, BuildLJScatter, LeapfrogIntegration) on the standard `ncu 5`
  scenario, ≥4 runs, plus end-to-end ms/iter from `time 5`.
- `perfcheck.ps1`: re-measure, compare vs baseline, tolerance ±5% per kernel
  (owner-tunable), report table. Runs at the end of nightly.
- Baseline updates follow the same policy as goldens: only with an explaining
  commit.
- Coordinate with the pending kernel-bench spec (`project_kernel_bench_spec`
  memory topic) — if the owner approves that spec first, N2 implements it
  instead of duplicating.

---

## Phase X — Remaining P2 items — OUT OF THIS ASSIGNMENT

1. **ABI drift guard**: command `abi` printing `sizeof`/`offsetof` for every
   struct in `shared_structures.h` (the .sdef-composed interop surface),
   compared against a committed text snapshot (`SimTests/abi_snapshot.txt`).
   Regeneration policy as with goldens. Add to smoke (it is instant).
2. **Negative-input corpus**: `SimTests/corpus/` with malformed substances /
   reactions JSON (truncated, wrong types, boundary values, dup names) and
   corrupted save files (truncated page, garbage header). Command `corpus`
   feeds each through the public API and asserts: rejected + no crash +
   `SimAPI_GetLastError` non-empty. Seed it with ~20 files; grow on every
   parser bug found.
3. **CI (deferred, owner call)**: host-only lane anywhere (build +
   `rebuildproto`, `q16`, `reactval`, `substances`, `abi`); GPU lane =
   self-hosted runner on the dev machine executing `smoke` + determinism.
   Becomes relevant with publication; not before.

---

## Acceptance summary (what "done" means per phase)

| Phase | In assignment | Headline gate |
|---|---|---|
| P0 | YES | `SimTests.exe smoke` = one command, aggregated table, clean `git status` after run |
| D0 | YES | `determinism` command runs; baseline divergence documented |
| D1 | YES | `determinism layout` bit-exact; NCU ≤ +50% per affected side; smoke green |
| D2 | YES | cross-process `determinism` cmp bit-exact; scene invariants + NCU unchanged |
| D3 | YES | determinism in smoke set; CLAUDE.md invariants section |
| G | REDUCED | golden infra + ONE committed golden; `saveloadeq` implemented and run green once; results in the progress report |
| F | no | (future) per-module: `determinism full --with <module>` PASS |
| R | no | (future) design note approved first |
| N | no | (future) nightly.ps1 + perf baseline compare |
| X | no | (future) abi / corpus / CI |

**Assignment acceptance** = P0 + D0–D3 + reduced-G gates green, plus a
complete `docs/qa_determinism_progress.md` (per protocol §0a) with an empty —
or explicitly owner-handed — deferred-items ledger.

## Owner decision points

All previously open design questions are RESOLVED (design doc APPROVED with
its §6 defaults; G scope reduced per the 2026-07-07 directive). Remaining
owner decisions are all OUTSIDE this assignment (Phase F scheduling,
additional golden scenes, N2 vs kernel-bench spec, Phase R design review).
Under protocol §0a the implementer raises NEW questions only inside the
pre-start question window; after "Let's go" — decide, document, flag.
