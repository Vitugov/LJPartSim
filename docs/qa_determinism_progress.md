# QA Infrastructure & Determinism — Progress Report

Working document per protocol §0a of `docs/qa_determinism_plan.md`.
Written for the acceptance reviewer. Started 2026-07-07 after "Let's go".

Owner clarifications received in the question window (before start):
1. The plan + design doc go into the first commit.
2. `react_r13_save/` may be deleted in P0.4 (along with the sanctioned litter).
3. This report is written in English.
4. Avoid perf measurements unless they are an explicit gate; keep the mandatory
   ones fast; check the GPU is free before AND right after each measurement.
   Other GPU-using tasks run in parallel — anomalous numbers get re-measured
   before being declared a budget violation.
5. Base = current master; nobody else commits to master during the assignment.
   Commit after every step.

---

## Step log

### P0.1 — Split SimTests (dispatcher / harness / common / scenarios / bench)

Status: DONE

Gate results (all green, run from `x64\Release`):
- solution builds (VS2022 MSBuild, incremental);
- `SimTests.exe` (no arg) prints the generated help, exit 0;
- unknown command prints help, exit 2 (flagged behavior change, see below);
- `q16` PASS, `rebuildproto` PASS (directed + 20000-iter fuzz), `shmem` ALL OK;
- `saveload` PASSED (full=486, holed=390, loaded=390);
- `playpause` PASS (capped speed 1010);
- `constactive` PASS; `genhook` PASS; `memcheck 6 300` PASSED (final_visible=16660);
- `ljfuse` (the old no-arg): Water self-variance PASS (max_rel=0.0 — bit-exact),
  Benzene self-variance PASS (max_rel(|ref|>1)=7.9e-08);
- `cmp Water_a.bin Water_b.bin` → BIT-EXACT/PASS.

Pre-work survey (facts the split is based on):
- `kernel.cu` = 2 676 lines; 33 dispatched commands + no-arg (LJ fuse) +
  a dead "legacy scenarios" block after the final `return 0` (lines 2558-2676).
- Sibling files already split out: kernel_bench, fields, gravity, coulomb,
  reactions, openworld, twolayer (.cu) + substances (.cpp), each with a .h.
- SimTests had NO `.vcxproj.filters` file — one is created fresh.
- lz4/spdlog/nlohmann integration comes via `external/*_integration.props`
  (confirmed — G1's lz4 dependency is already linked).

Decisions taken (protocol §0a — implementer's calls, flagged for review):
- **`shmem` needs a home** — the plan's file list omits it; created
  `scenarios/shmem_test.cu` (it includes LJ pipeline `.cuh` headers, so it must
  be a CudaCompile TU).
- **Command-less functions preserved** (pure code motion, nothing deleted
  beyond the sanctioned dead block): `RunStressTest`, `RunWaterFlowBugRepro` →
  `scenarios/stress_test.cu`; `RunGridBenchmarkSweep`, `RunThroughputBenchmark`,
  `TestCameraUpdate`, `WarmupAndProfileSingleIteration` →
  `bench/throughput_bench.cu`.
- **`q16_test.cu` stays a CudaCompile TU** (the plan allowed .cpp; .cu is
  zero-risk — the tested policy header is used from device code elsewhere).
- **Include convention**: SimTests adopts project-root-relative includes
  (`"common/worldgen_json.h"`, like Sim does): `$(ProjectDir)` added to the
  ClCompile IncludePath and the CudaCompile include list. Moved files get their
  two include lines fixed; otherwise byte-identical.
- **`$(SolutionDir)\InfiniteGpuWorld;$(SolutionDir)\GCore` added to the
  ClCompile IncludePath** so `rebuildproto_test.cpp` (host-only per plan) can
  include `rebuild_protocol.h`.
- **All `cmd_*` argv adapters live in `main.cpp`** next to the Command table
  (moved scenario files stay untouched; new scenario files export their `Run*`
  functions through small per-file headers, following the existing
  `*_test.h` convention).
- **Device banner** (`Running on <GPU>, CC x.y` + build stamp) moved to a
  helper in `common/scenario_utils.cu` — main.cpp is a ClCompile TU without
  CUDA include dirs.
- **Unknown-command behavior changed** (flagged): the old dispatcher fell
  through to the LJ-fuse validation on ANY unrecognized first arg; now an
  unknown command prints help and exits 2. The plan sanctions no-arg = help;
  falling through on typos was an accident of the old if-chain, not a
  documented behavior.
- **Extracted to `common/scenario_utils`**: device banner, `load_substances_file`,
  `RHO_FACTOR`, AccelDump load/compare (the `cmp` core), and a generic
  poll-without-tick zone activation helper (`activate_zone_no_tick`, copied
  from reactions_test.cu's make_zone semantics — for D0's use). Sibling tests
  keep their local copies in P0.1 (pure motion; no logic edits in moved files).

### P0.2 — Minimal shared harness

Status: DONE

- `harness.h`: `CHECK` returns the condition (composes with `ok &= …`),
  `REQUIRE` returns 1 from the enclosing fn — documented as int-returning-only
  (in a bool fn `return 1` would read as PASS), `SECTION`, `harness::summary()`.
- Retrofits (mechanical only, per policy): `rebuildproto_test.cpp` — all 17
  `ok &= (…) || (std::cerr …, false)` patterns → `ok &= CHECK(…)` (the fuzz
  loop's violation prints are not that pattern and stay); `constactive_test.cu`
  — the `expect` lambda now routes through CHECK.
- Gates: both run green with unchanged pass/fail semantics
  (rebuildproto 17 passed/0 failed; constactive 9 passed/0 failed).

### P0.3 — `smoke` aggregator

Status: DONE

- `SMOKE_SET` table in main.cpp next to the Command table (the ONE place;
  D3 appends to it). Children run via CreateProcess on the own exe path —
  a crash in one test cannot kill the runner.
- Gate: full official run all PASS, runner exit 0
  (shmem 0.1s | saveload 1.4s | playpause 6.9s | constactive 0.7s |
  genhook 0.3s | rebuildproto 0.1s | memcheck 6 300 1.3s).
- Forced-failure check: a TEMP entry `cmp __no_such_a.bin __no_such_b.bin`
  showed FAIL/exit=2 in the table and flipped the runner to exit 1; entry
  removed after the check.

### P0.4 — Test artifacts under test_out/

Status: DONE

- `harness::out_path(name)` creates `test_out/` (idempotent — robust for smoke
  child processes) and prefixes every artifact path. Every hardcoded artifact
  literal in the test sources (dumps `*.bin`, save dirs `test_save*`/`tl_save`/
  `openworld_save`, `cache_genhook`, `zone_poll.bin`) now routes through it —
  verified by grep: zero remaining raw artifact literals.
- NOT rerouted (documented boundary): `simulation.log` — written by Sim.dll
  (spdlog) into the CWD, not a test-written artifact; openworld reads it from
  the CWD. `*.log` is already gitignored, so the acceptance holds regardless.
- `.gitignore` += `test_out/`. Deleted stale litter: root `*.bin`
  (zone_poll, coul*, react_*), `react_r13_save/` (owner-approved),
  `SimTests/simulation*.log|test_log.txt|simulation_test.txt`.
- Gate: full `smoke` green; saves land in `test_out/` (test_save,
  test_save_playpause observed); `git status` after the run shows no new
  untracked files outside `test_out/`.

### P0.5 — Documentation sync

Status: DONE

- `.claude/CLAUDE.md` Testing section rewritten: no-arg = help, `smoke`
  aggregator + the one-place SMOKE_SET, `ljfuse`, harness + out_path/test_out,
  new SimTests layout in the project tree.
- NOTE for the acceptor: `.claude/` was gitignored at the time,
  so the CLAUDE.md change exists on disk only and cannot be
  committed — the P0.5 commit carries this report entry as the record.

### D0 — `determinism` command (baseline, expected DIVERGED)

Status: DONE

- `scenarios/determinism_test.cu` + `common/lmol_compare.h` (bit-exact LMOL
  comparator: domains matched by grid offset, per-array memcmp, first-diff
  report + totals). Subcommands: `determinism [updates] [layout]`,
  `determinism dump <path> [n]`, `determinism cmp <a> <b>` (the cmp
  subcommand is an addition — the plan's cross-process check needs an LMOL
  comparator entry point; the existing `cmp` command compares ACCEL dumps).
- Scene: fixed 2-substance catalog (single-site DetMono + two-site DetDimer;
  fill uses the DIMER so torque paths are exercised — the "mixed-substance"
  requirement is realized at catalog level, one fill type per worldgen
  strategy), Uniform fill seed 20260707, camera 450² at origin, 4x4
  const-active zone at grid 20 (poll-without-tick activation), paused stepped
  loop, gated features dormant. 65 active domains / 3 640 molecules.
- **Scene design decision (flagged)**: `mode=layout` initially compared the
  RAW worldgen output (no prep had ever run — trivially bit-exact, proved
  nothing). Layout mode now runs the preparation exactly once via
  `SimAPI_DebugPrepareLJ` (molecules prep incl. the D1-target chunk-sort
  scatter + LJ prep, zero integration steps) before dumping.
- Baseline (the point of landing D0 first — all DIVERGED as expected):
  - `determinism 0 layout`: DIVERGED, 460 mismatched elements of 21 840
    (pos+vel only — an index permutation, not physics; type/orient/angvel/
    lambda match because the permuted values are identical);
  - `determinism 200` (full): DIVERGED, 462 mismatched elements;
  - cross-process `dump`+`cmp` (50 updates): DIVERGED, 532 mismatched.
  Structural compare OK in all three (no molecule loss).

### D1 — Canonical layout

Status: DONE (all gates green)

Implementation decisions (flagged for acceptance review, §0a rule 2b):
1. **Rank fused into the scatter kernel** (design doc §2 sketched a separate
   `RankMoleculesInChunks` op + workspace `dest[]` scratch; §6.2 left the rank
   placement to implementer benchmarking). The racy cursor draw now lands in a
   SHARED (key, old-index) table, chunk segments are sorted in place, and the
   existing register-staged payload move reads BY CANONICAL SLOT (gather loads,
   coalesced writes). Zero global scratch, zero extra global traffic, zero
   extra launches, no data-structure changes. Budget formula unchanged
   (the one kernel = rank + scatter).
2. **Key**: the design's `k0 = pos(32)|vel.top16²` assumed a quantized
   position; `mol_pos_t` is float2, so k0 = the full 64-bit position bits and
   the tie fallback starts at velocity — the doc's fallback chain, stronger
   primary key.
3. **Physical segment SORT abandoned for COUNTING RANK** (two iterations):
   v1 implemented an in-shared odd-even transposition sort (bitonic needs pow2
   padding that does not fit shared) — NCU measured it 1.7–5x over baseline on
   both sides (WAY over the 1.5x budget): a compare-exchange network serializes
   into O(n) synchronized phases per segment. v2 (`segment_rank` in
   segment_sort.cuh): every element independently counts the segment elements
   that precede it under a strict total order — ranks are a permutation, the
   caller scatters to `start + rank`. O(n²) compares but synchronization-free
   and massively parallel; the molecules side keeps the EXACT pre-D1 staging
   pattern (coalesced register loads, scattered writes), only the target slot
   computation changed. The reusable Phase-F primitive is `segment_rank`.
4. **LJ side key** = (mol_ref raw << 8 | lj_id) — same canonical function as
   the doc's (dir, mol_idx, lj_id) tuple (any fixed injective mapping of the
   same fields); unique within a window, no tie fallback needed.

Scene revision along the way (flagged): the D0 fill substance was upgraded
2-site dimer → 5-site star (span 8.4) and density 0.4 → 0.85. Reason: with
<= 2 per-molecule accumulation fragments float addition is COMMUTATIVE, so the
atomicAdd order race is invisible — `determinism full` passed bit-exact even
PRE-D2 on the dimer scene. The star regularly fragments into >= 3
contributions (multi-chunk + cross-domain), which is what D2's gate needs to
be able to detect at all.

Gate results so far:
1. `determinism 0 layout` — **BIT-EXACT PASS** (65 domains / 1950 molecules).
2. Self-variance (ljfuse): Water AND Benzene now **max_rel = 0.0, bit-exact**
   (pre-D1 Benzene showed 8.8e-07 atomic-order noise on the same frozen-prep
   methodology — the canonical layout removed the observable noise).
3. `smoke` — all PASS.
4. NCU budget — **GREEN, all positions within 1.5×** (median
   `gpu__time_duration.sum`, 4 runs × 2 scenes: `ncufull 3` = Water 1M
   molecules, `ncufull 5` = Benzene 1M sites, both 0.95 hex-max; one profiled
   Update = 4 Scatter instances + 2 BuildLJScatter instances, compared
   per-position; GPU checked free before/after):

   | kernel/instance | old µs | new µs | ratio |
   |---|---|---|---|
   | W Scatter #1/#2/#3/#4 | 137.5 / 42.2 / 134.1 / 42.2 | 174.5 / 55.0 / 168.6 / 55.0 | 1.27 / 1.30 / 1.26 / 1.30 |
   | W BuildLJScatter #1/#2 | 107.4 / 14.1 | 127.9 / 16.0 | 1.19 / 1.13 |
   | B Scatter #1/#2/#3/#4 | 50.8 / 29.5 / 48.6 / 29.5 | 72.2 / 38.4 / 70.1 / 38.4 | 1.42 / 1.30 / 1.44 / 1.30 |
   | B BuildLJScatter #1/#2 | 92.1 / 10.8 | 123.7 / 12.1 | 1.34 / 1.12 |

   Worst position 1.44× (Benzene molecules scatter) — inside the +50% budget.
   Measurement incident worth knowing: `ncufull` CHILD PROCESSES HANG ON EXIT
   under NCU (pre-existing — the very first probe run's child was found alive
   an hour later). Accumulated hung children exhausted GPU memory and stalled
   one measurement session; the v2 numbers above were (re)taken on a verified
   clean GPU, killing each hung child between runs. Logged in the deferred
   ledger as an observation.
5. `determinism 200` (full) — **BIT-EXACT PASS already after D1** (plan
   expected DIVERGED until D2). Analysis: (a) most molecules produce <= 2
   accumulation fragments -> commutative; (b) the residual 1-ulp accel noise
   sits below the velocity ulp in `v += a*dt` and is absorbed by rounding.
   Cross-process `dump`+`cmp` (100 updates) also BIT-EXACT. This does NOT
   void D2: the float atomics remain formally order-dependent (pre-D1
   Benzene accel noise proves the race is real); D2 turns "deterministic on
   this scene" into a guarantee.

Part C audit (design doc — no code expected, verified on the current tree):
- `BuildMolWindowRefs` — windows composed in fixed neighbor order (no atomics
  on the layout path);
- `BuildVerletList` — no atomics (verified 2026-07-07);
- histograms / offsets — integer atomicAdd counts, commutative → canonical;
- transfer receiver cap (`2_transfer_molecules_operation.cuh`) and leaves cap
  (`0_collect_leaving_molecules_operation.cuh`) under OVERFLOW — declared out
  of determinism scope (overflow already means physics loss), not fixed.
- Commit granularity revision (flagged, §0a rule 2b): the plan asked for
  Part A and Part B as separate commits with separate gates; after the v1→v2
  algorithm pivot both parts were validated as a UNIT (layout gate, NCU
  session) — splitting post-hoc would create untested intermediate states, so
  D1 lands as one commit.

### D2 — int32 fixed-point acceleration accumulation

Status: DONE (all gates green)

One commit, all sites (the domain.h type flip makes it atomic by
construction). Inventory converted exactly per the plan table (re-grepped
before starting — matched):
- `ACCEL_FIXED_*` constants in physics_config.h (BITS=27, headroom
  static_assert), `accel_accum_t = int32_t` in base_types_declaration.h
  (`ang_acc_t` removed — it existed only for the accumulator field);
- encode/decode helpers next to `clamp_acceleration` — the encode carries the
  owner-sanctioned partial-sum clamp comment; a non-finite contribution
  encodes to 0 (pre-D2 a NaN poisoned the full sum and the integrator
  sanitized it to zero — now only the broken fragment is dropped);
- writers: LJInteraction representative (encode → atomicAdd int),
  force hand / gravity apply (exclusive writers, plain int add of encoded
  contribution), coulomb_pair cache + pair scatter (MECHANICAL conversion —
  Coulomb's own determinization stays Phase F);
- reader: integrator decodes; the existing full-sum clamp + angular clamp
  stay (absorb the <=16-contribution overshoot);
- zero writers: integrator/cleaning/reaction spawn/content spawn/worldgen
  fillers/debugZeroAccelKernel → `= 0`;
- dump path (debug_run_lj_and_dump): host-side decode to float — dump format
  and `cmp` unchanged (power-of-2 scale ⇒ decoded floats are exact images).
- Verified per plan: save/load stale bits are zeroed by molecules-prep
  Cleaning before any integration read; frozen-skin zero-after-read unchanged.

Gate results:
1. `determinism full 200` (in-process) — BIT-EXACT PASS.
2. **Cross-process `dump`+`cmp` (200 updates) — BIT-EXACT PASS (headline).**
3. Self-variance (ljfuse) — Water + Benzene PASS.
4. `smoke` PASS; `thermo 60` PASS; `openworld 60` PASS; `twolayer 60` PASS.
5. LJInteraction NCU (median `gpu__time_duration.sum`, 4 runs per side per
   scene; A/B via git-stash of the D2 changes + full rebuilds each way):
   - `ncu 3` (Water 1M sites): pre 255.2 µs → post 245.7 µs (−3.7%);
   - `ncu 5` (Benzene 1M sites): pre 443.5 µs → post 430.0 µs (−3.0%;
     one pre-side run measured 1 167 µs — a parallel-task interference
     outlier per the owner's heads-up, absorbed by the median).
   int32 atomics measure marginally CHEAPER than float atomics — no
   regression, gate green.
6. `time 5` end-to-end: pre 8.36/8.33 → post 8.30/8.17 ms/Update — within
   noise (marginally faster), gate green.
   After the stash-pop full rebuild, `determinism full 200` and the
   cross-process pair were re-verified BIT-EXACT on the final binary.

### D3 — Lock it in

Status: DONE

- SMOKE_SET += `determinism 0 layout` | `determinism 50` | the cross-process
  pair expressed as three plain child entries (`dump` ×2 + `cmp` — no special
  runner mechanism needed). Added wall time ≈ 3.6 s (budget ~1 min). Full
  smoke green (12 entries).
- CLAUDE.md: the old "no cross-process bit comparisons" prohibition REPLACED
  by a "Determinism invariants" subsection — validity conditions (same binary
  + same GPU arch + fixed command schedule), PLAIN-pipeline scope statement
  (gated features void it; Phase F = per-module path in), rules for future
  code (encode helpers, no float atomics into sim state, no arrival-order
  layout compactions, keep the determinism smoke green), historical note
  pointing at D1. (CLAUDE.md is gitignored — on-disk update, recorded here.)
- Project memory updated (qa topic + MEMORY.md index; the old cross-process-
  nondeterminism topic marked HISTORICAL).

### G1 — Golden infrastructure (+ exactly ONE committed golden)

Status: DONE

- `golden record <name>` / `golden check <name>` (scenarios/golden_test.cu);
  registry table maps a name to a fixed scenario + update count. Storage:
  `SimTests/goldens/<name>.bin.lz4` (block-lz4 with a small header; goldens
  live in the REPO, resolved relative to the exe). NOT in smoke.
- The ONE committed instance: `d0_star` = the D0 determinism scene at 200
  updates (3.4 KB compressed).
- Cycle proven end-to-end: record → check BIT-EXACT/PASS; TAMPER test (one
  byte flipped in the .lz4) → check FAIL exit 1 with the LMOL diff report →
  restore → PASS again. Check re-verified green after a SimTests rebuild.
- Regeneration policy added to CLAUDE.md (commit must explain WHY the
  physics changed; a failing check without one is a regression).

### G2 — `saveloadeq` (single verification run)

Status: DONE

- `saveloadeq [n1=100] [n2=100]` (scenarios/saveloadeq_test.cu): D0 scene →
  n1 updates → Save (waits out SaveInProgress so the snapshot is exactly the
  n1 state) → n2 updates → dump A; fresh instance → Load → SAME activation
  as the fresh side (Load restores content + settings, NOT the active set —
  the first attempt polled passively and timed out; the fix re-runs the
  scene's camera+zone activation, exported as ActivateDeterminismScene) →
  n2 updates → dump B.
- **Verification run: `saveloadeq 100 100` → A == B BIT-EXACT/PASS**
  (65 domains / 1950 molecules, 0 mismatched elements). A saved world
  resumes exactly. Not wired into smoke (per plan).
- G3 (divergence bisect) — NOT implemented: no D1/D2 gate failure ever
  needed it, and it does not fall out of the D0 comparator for free (per-K
  checkpoint dumps need scene plumbing). Goes to the deferred ledger as
  designed-optional.

---

## For the acceptor (final section)

**Assignment: P0.1–P0.5, D0–D3, G1+G2 — ALL DONE.** 11 commits on master
(26399b6 … 8599df8 + the sanitizer note below). Every phase gate ran green;
the numbers are in the per-step logs above.

The headline in one line: **the plain pipeline is now bit-exact reproducible
across processes** (same binary, same GPU arch, fixed command schedule) —
`determinism` layout / full / cross-process live in the smoke set, a
committed golden guards the D0 scene, and `saveloadeq` proved a saved world
resumes bit-exactly.

Due diligence beyond the required gates: `compute-sanitizer --tool memcheck`
over `determinism 50` (exercises the new D1 rank kernels + D2 int
accumulators on the 5-site-star scene) and over `memcheck 6 500` — **0 errors
on both**; `determinism 50` stays BIT-EXACT even under the sanitizer's
serialization.

What to verify (suggested acceptance pass):
1. `SimTests.exe smoke` from `x64\Release` — 12 entries, all PASS.
2. `SimTests.exe golden check d0_star` — BIT-EXACT/PASS.
3. `SimTests.exe saveloadeq` — BIT-EXACT/PASS.
4. Skim the flagged decisions: D1 counting-rank pivot (v1 sort was 1.7–5x
   over budget), D1 single-commit (vs A/B split), full-position k0, the D0
   scene hardening (5-site star — the commutativity trap), G1+G2 single
   commit, the `determinism cmp` subcommand addition.
5. The sanctioned physics change (partial-sum clamp) is documented at
   `encode_accel` in acceleration_helpers.cuh, per the plan.

Known limitations (by design, in CLAUDE.md):
- The guarantee covers the PLAIN pipeline; enabling thermostat/fields/
  coulomb/reactions voids it until Phase F (the per-module race table is in
  the plan).
- Overflow regimes (capacity drops) stay out of scope.
- Cross-arch / cross-compiler reproducibility out of scope.

Owner decisions that remain open (all OUTSIDE this assignment):
Phase F scheduling; more golden scenes; N2 vs the pending kernel-bench spec;
Phase R design review. Plus one NEW observation for the owner: the
NCU-child-hang (ledger item 1) may deserve a look before Phase N automates
profiling.

### Deferred-items ledger

0. **[designed-optional, deferred] G3 `determinism bisect`** — the plan makes
   it conditional ("implement only if it falls out cheaply OR is needed to
   debug a D1/D2 gate failure"). Neither condition fired: no gate failure
   needed bisection, and per-K checkpoint dumps need extra scene plumbing.
   If a future divergence hunt needs it, the pieces exist (SetupDeterminismScene
   + the LMOL comparator).
1. **[observation, owner FYI] `ncufull`/`ncu` SimTests children hang on exit
   under Nsight Compute** (pre-existing, seen on the pre-D1 build too). Each
   profiled run leaves a ~0.7–4 GB zombie holding GPU memory; enough of them
   stall subsequent profiling. Workaround: kill SimTests.exe between NCU
   sessions. Not investigated further (out of assignment scope).

   **Follow-up 2026-07-07 (investigated + guarded).** The hang did NOT
   reproduce in 8/8 attempts on the current build (NCU 2025.4.1 — same
   install as during the hangs — driver 610.62): `ncu 3/5`, `ncufull 3/5`
   with the fast metric, `--set full` + `--export` (44-pass replay), and a
   4-run back-to-back series under a parallel `time 3` GPU load. Every child
   exited cleanly; no debugger stacks could be captured (WinDbg/cdb stands
   ready via the store package's `cdbX64.exe` alias if it ever recurs). Most
   plausible reading: a wedged driver/injection state that a reboot has since
   cleared — the symptom was hard-reproducible on 07-04..05, gone on 07-07.
   Since Phase N (nightly profiling) cannot tolerate even a rare zombie, a
   guard is now in place: `arm_exit_watchdog()` (SimTests
   `common/scenario_utils`) — armed by the profiling commands
   (`ncu`/`ncufull`/`ncugather`/`bench`) once all profiling output and
   artifacts are flushed (before the scenario's final `SimAPI_Shutdown` +
   again in the `cmd_*` adapter, idempotent). If the process is still alive
   120 s later, a detached thread prints a loud `EXIT-WATCHDOG` stderr line
   and `TerminateProcess()`es with the scenario's exit code — bypassing
   CRT/static-dtor/DLL-detach teardown (the layer NCU injection can
   deadlock). Report data is unaffected: by arm time all profiled kernels
   have completed and the data lives in the ncu host process (same reasoning
   as ncu's own `--kill` option). Normal exits never reach the timeout;
   smoke + a profiled `ncu 5` run verified green with the guard in.
