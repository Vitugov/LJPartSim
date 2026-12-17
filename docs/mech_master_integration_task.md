# Integrating the mech branch (tunnel/axis/pin) into master (task)

Status: TASK for the executor. Context: the feature is fully implemented in branch
`claude/hopeful-sanderson-91c7a6` (worktree
`.claude/worktrees/hopeful-sanderson-91c7a6`, report `docs/mech_objects_report.md`,
7 commits `020ed61..0c133a7`), BUT its base is `f89c53e`, BEFORE master's determinism
block. Since then master has received: **P0.1–P0.5** (SimTests restructuring:
main.cpp with a Command table + harness.h + scenarios/ + smoke aggregator),
**D0–D3** (determinism: canonical chunk sort by counting rank; **int32
fixed-point acceleration accumulators — `accel_accum_t`**; determinism gates in
smoke), **G1/G2** (goldens + saveloadeq), the NCU exit guard. The task is to merge
mech into the current master, adapting it to D2 and the new SimTests, and to run the full
new gate set.

Textual overlap is only 6 files (checked with `comm` over the diffs):
`Sim/Sim.vcxproj`, `Sim/Sim.vcxproj.filters`,
`Sim/physics/reactions/reaction_execute.cuh` (master: 6 lines),
`Sim/physics/world_simulation_manager.cu` (master: 22 lines),
`SimTests/SimTests.vcxproj`, `SimTests/kernel.cu` (master: −2676 lines —
the dispatcher moved to main.cpp). The real work is the SEMANTIC adaptation
of the mech code, which master has never seen, to the D2 representation of accelerations.

---

## Mode of work: AUTONOMOUS

- The question window is after reading the task, before the owner's command "Go" («Поехали»).
  After that — autonomous: if something does not work as specified → independent revision with a
  justification in the report; if it does not block — defer it to the end.
- **Report**: continue `docs/mech_objects_report.md` with a new section
  "Integration into master" («Интеграция в master») (the same living format: chronology, forks, gates
  as they are, a final block for the acceptor).
- Micro-details — decide yourself, note them in the report.

## Key decisions (I1..I7)

### I1. Strategy: merge master INTO the branch, then branch → master

- In the branch worktree: `git merge master` (NOT rebase: 7 commits × repeated
  conflicts cost more than a single merge resolution; the history of the steps is preserved).
- Resolving the 6 conflicts:
  - `Sim.vcxproj`/`.filters`, `SimTests.vcxproj` — union (both sides
    added files; master has new scenarios/* in SimTests, mech has
    mech_test.cu, which moves to scenarios/ at step I3).
  - `reaction_execute.cuh` — both changes are local (master: a D1/D3 fix;
    mech: a `slot_is_protected` guard at the event level) — keep BOTH.
  - `world_simulation_manager.cu` — the mech version is much wider (interleaved
    completion); graft master's edit (22 lines, probably a D2 instantiation) into the
    mech version, after reading the diff `f89c53e..master` for this file.
  - `kernel.cu` — take the master version (truncated); do NOT restore the mech dispatcher and
    includes — they are ported into main.cpp (I3).
- ⚠️ The build right after the merge MUST fail (mech kernels read/write the
  accel arrays as float, and they are now `accel_accum_t`/int32) — this is
  expected and useful: the compiler will point out most of the I2 adaptation points.
- After a green integration: merge the branch into master (locally; do NOT push without
  the owner's command).

### I2. Adapting to D2 (int32 fixed-point accumulators) — the heart of the task

Master's contract: every writer into the accumulators encodes its contribution via
`encode_accel`/`encode_ang_accel`, reading goes via `decode_accel`/`decode_ang_accel`
(`physics/helpers/acceleration_helpers.cuh`); the integrator:
`acc = clamp(decode(int2)) ; acc += gravity` (`molecules_integration_operation.cuh:111-121`).
A sample of an adapted third-party writer is ForceHand
(`force_hand_operation.cuh:85-89`: encode → flat int-add).

- **AccelExchange, pin**: sum the twins IN INTEGERS:
  `q_sum = q_f + q_b` component-wise (linear int2 + angular int), write to
  BOTH twins. This is BETTER than the old float version: int addition is
  associative and exact, bit-identity of the twins holds by construction, and encode/decode
  are not needed in the exchange at all. The clamp of the full sum stays in the integrator,
  as for everyone.
- **AccelExchange, axis — ⚠️ known breakage**: the trick "linear accel = −g,
  `clamp(−g)+g == 0` bit-exactly" does NOT work under fixed-point:
  `decode(encode(−g)) = round(−g·S)/S ≠ −g` in general → a residual
  ε-acceleration every sub-step → the axis centre slowly drifts, scene D
  (bit-exact centre) will fail. **Accepted decision — re-pin the state**:
  - AccelExchange (every sub-step): linear accel = `encode(−gravity)`
    (minimizes the transient), **velocity = 0**, **position = anchor from
    the registry** (the pose bits, the registry already holds them for rebind);
  - PoseCapture (after the LAST integration): for axis additionally
    **velocity = 0, position = anchor** — at the update boundary the centre is bit-exact
    and v == (0,0) exactly, scene D's asserts are kept without relaxation.
  The residual ε effect is confined within a single sub-step (a shift ≤ ε·dt² — below
  the position quantum) and is erased by the re-pin. The angular channel of the axis is an int sum, as
  for pin.
- **T1 (tunnel weigh)**: `w = |decode_accel(int2)|` (+ angular if
  needed via `decode_ang_accel`).
- **⚠️ AUDIT OF SILENT CONVERSIONS — the main silent risk of the integration.**
  `float ax = acceleration_x[i];` COMPILES (int→float implicit) and yields
  the raw fixed-point value with a scale error of ~ACCEL_FIXED_SCALE times.
  The compiler will NOT catch such places. After fixing the explicit build errors, a
  mandatory grep audit of ALL accesses to `acceleration_x|acceleration_y|
  angular_acceleration` in `Sim/physics/mech/**` and `SimTests/**mech**`:
  every read goes through decode, every write through encode or int arithmetic,
  a literal zero is allowed (0 == 0 in both worlds). The audit result goes into the report as
  a table (file:line → how it was adapted).
- D1 (canonical layout) does not affect mech: rebind searches by position bits,
  the slot order is irrelevant to it; the T2 sorting of proposals by src slot
  stays (determinism at the capacity ceiling).

### I3. Porting the tests into the new SimTests

The new layout (master): `main.cpp` — a Command table (dispatch + help from
ONE list) + argv adapters; `harness.h` (CHECK/REQUIRE/SECTION/summary —
MANDATORY for new tests; artifacts only via `harness::out_path()` →
`test_out/`); scenarios — `scenarios/<name>_test.cu/.h`. A sample port is
`cmd_twolayer` (`main.cpp:209`, table `main.cpp:370`).

- `SimTests/mech_test.cu` → `SimTests/scenarios/mech_test.cu` + `.h`;
  convert all scenes A..J to the harness (CHECK/REQUIRE/SECTION instead of
  home-grown asserts), dumps/artifacts — via `out_path()`.
- `main.cpp`: `cmd_mech` (+ a soak-seconds argument modelled on twolayer) +
  a row in the Command table; `mechsoak` (the sanitizer target) — as a separate
  table row or a `mech soak` subcommand — decide on the spot, note it in the report.
- `SimTests.vcxproj` + `.filters`: mech_test in `scenarios` (mirror of the directories).
- Do not drag mech traces over from `kernel.cu` (I1).
- Do NOT add mech to SMOKE_SET without the owner's decision (the step-0
  window question, the recommendation is below under "Questions").

### I4. The gate set after integration (full, new)

All — from `x64\Release`:

1. **`SimTests.exe smoke`** — the aggregator of master's set: shmem | saveload |
   playpause | constactive | genhook | rebuildproto | memcheck 6 300 |
   **determinism 0 layout | determinism 50 | determinism dump ×2 + cmp**.
   The determinism gates must stay green: mech is entirely host-gated,
   the single-layer plain path is structurally untouched.
2. **`golden check`** over all committed goldens (`SimTests/goldens/`) —
   plain physics did not change, so PASS; a failed golden without an explanation is
   a regression, full stop (project rule).
3. **Feature smokes**: substances | f10accept | reactval | reactions | openworld |
   fieldcore | coulomb | twolayer.
4. **`mech` full** (A..J + soak ≥60 s) + **compute-sanitizer over
   mechsoak** (0 errors).
5. **Self-variance** (DebugPrepareLJ → two dumps → cmp in one process):
   the expectation AFTER D2 is **bit-for-bit (max_rel = 0.0) for both Water AND
   Benzene** (int accumulation removed the warp-aggregation order variation
   that gave 8.9e-07 in the mech branch report). A non-zero variation =
   investigate, do not rationalize.
6. **Axis scene D** — bit-exact centre + v==0 exactly (the I2 re-pin gate).
7. Perf comparison (2 tunnels + 10 bodies vs none) — re-measure on a card
   free of foreign processes (check before measuring); record it.

### I5. Determinism bookkeeping

- mech is a host-gated feature: active bodies/tunnels TAKE the world out of the
  plain pipeline's guarantee (their own atomics in proposal buffers, etc.), like
  thermostat/fields/reactions. Add mech to the catalogue of gated features of Phase F
  (`docs/qa_determinism_plan.md`) and mention it in the Testing section of CLAUDE.md
  (the SCOPE paragraph).
- Inside the feature itself the invariants hold (T2 — a serial sorted
  commit; rebind — a deterministic min-slot): note in the catalogue as
  "per-module path: close to deterministic, not certified".

### I6. Documentation

- **CLAUDE.md**: the pipeline paragraph (interleaved two-layer completion +
  mech phases in parentheses in the host-gated notation), Project Structure
  (`physics/mech/`), Public API (+4 exports), Testing (`mech` in the list of
  commands). Minimal edits, in the style of the existing ones.
- `docs/mech_objects_report.md` — a new section (see "Mode of work").
- Fix the stale entry No. 4 of the revisions summary in the mech branch report
  (the summary says "RWF_PROTECTED in propose", the code and step 5 say "guard in
  the executor at the event level"; bring the summary in line with the fact).

### I7. ParticleCraft

The wrapper code is already in PC master (9f516e2). After a green integration: rebuild the
solution → post-build lays out a fresh Sim.dll → commit the dll to PC
(sample c008268). Nothing else.

## Order of steps (= commits; the tree is green after each, except the explicit step 1-a)

0. **Reading** (not a commit): diff `f89c53e..master` for
   `molecules_integration_operation.cuh`, `molecules_cleaning_operation.cuh`,
   `1_scatter_molecules_by_chunks_operation.cuh` + `segment_sort.cuh`,
   `reaction_execute.cuh`, `world_simulation_manager.cu`;
   `acceleration_helpers.cuh` in full; `force_hand_operation.cuh`
   (the sample writer); `main.cpp` (Command table + cmd_twolayer as a
   sample) + `harness.h`; the golden mechanics. Start a report section.
   Questions to the owner — HERE (after "Go" — autonomous).
1. **Merge + D2 adaptation** (one commit: cannot be built separately —
   a merge without adaptation does not compile):
   a) `git merge master`, resolve the 6 files per I1;
   b) the I2 adaptation (int sum for pin, re-pin for axis, decode in T1) until a clean build;
   c) grep audit of silent conversions (table into the report);
   d) gate: smoke (with determinism) + mech A..E + scene D bit-exact.
2. **Port of SimTests (I3)**: scenarios/mech_test + harness + Command table +
   vcxproj. Gate: `mech` full, the `smoke` aggregator.
3. **Full verification (I4)** in one run, everything into the report (including goldens
   and self-variance with the new expectation 0.0).
4. **Documentation + bookkeeping (I5, I6)** + finalizing the report section.
5. **Merge the branch into master** (locally, WITHOUT push) + **PC dll (I7)**.

## ⚠️ Build — pitfalls (updated for the merge)

- After the merge — ONE full `/t:Rebuild` (the merge touches dozens of `.cuh` of
  both sides; a selective touch is unreliable precisely here). After that — the usual
  incremental mode: edit a `.cuh` → touch the instantiating `.cu` files
  (`world_simulation_manager.cu`, `SimTests/kernel.cu`/`main.cpp` — check
  who instantiates the mech kernels in the new layout) → `/t:Build`; verification via
  `ptxas -v`.
- MSBuild strictly VS2022 (NOT vswhere/VS18):
  `"C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe" LJPartSim.sln /p:Configuration=Release /p:Platform=x64`.
- Worktree: `git submodule update --init` (external/nlohmann_json —
  a confirmed pitfall of the mech branch).
- Smokes with substances.json — from `x64\Release`. Remove-Item separately from
  Program-Files; do not kill foreign processes.

## Questions for the owner (step-0 window) — candidates

1. Add `mech` (a fast subset of scenes, no soak) to SMOKE_SET?
   Recommendation: yes — this is the freshest and most connected new surface
   (cross-layer coupling), and the twolayer precedent ("not in smoke") is weaker,
   because mech touches the reaction executor and WSM. The owner decides.
2. Confirmation of the strategy (merge, not rebase) and of the destination
   (merge into master locally, push — by a separate owner command).
3. The fate of the branch after the merge (delete the worktree or keep it).

## Executor's report

A continuation of `docs/mech_objects_report.md`, section "Integration into master":
a chronology of steps 0–5 with commits and the actual gate outputs;
the table of the I2 conversion audit; all forks of the merge resolution (which side was chosen and
why); the final block for the acceptor (what to check by hand: the K feel test,
an Editor run, perf on a free card — inherited from the mech report).
