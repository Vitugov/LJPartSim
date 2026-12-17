# Task for the executor: package 4A — phase restructure (kernel)

**STATUS: COMPLETED IN FULL** (2026-07-14, steps 0–9, all gates green,
final c648926; report — `phase_restructure_4a_worklog.md`). The document is
kept as a model of task setting; the owner's tails — push, Editor run.

Date of setting: 2026-07-14. Architect line; the spec and the constitution
were agreed with the owner in the 2026-07-14 session.

## Step 0 — MANDATORY: reading and questions BEFORE starting work

Read the documents IN THIS ORDER, collect ALL questions that arise into one
list and ask them to the owner BEFORE the first commit. Do not start
execution until the question list is closed: questions during the work are
also allowed, but everything that can be resolved at the entrance is resolved
at the entrance. The owner's answers are entered into the corresponding doc
IMMEDIATELY (docs are the only synchronization channel between threads;
process — handoff §4).

1. **`docs/architect_handoff_2026-07-10.md`** — entry into the context: the
   document map, package statuses, the working process (who decides, how to
   flag deviations), triggers of the future.
2. **`docs/phase_contracts.md` (the constitution, v2.3)** — the world state
   automaton (part A, including the new Prepared state), the cache validity
   table (part B), substep protocols (part C), sanctioned seam exceptions,
   load-bearing lines. §4 describes TODAY's code (banner); the target form is
   given by the spec.
3. **`docs/phase_restructure_plan.md` (the spec, v3)** — the subject of the
   work itself. ONLY package 4A is executed: goals §1, target structure §2
   (transition ring §2.2, lifetimes and bracket §2.5, tools §2.6, moves
   §2.7), commit plan §3 (11 commits, the gates are defined there as well),
   declared shifts §5, risks §6. §7 — rejected options (do NOT reinvent),
   §8 — recorded options (do NOT do). **Package 4B (§4) is NOT part of the
   task.**
4. **`docs/spatial_system_reference.md`** — the spatial reference:
   domains/chunks/windows H0-H2, the PairList family, the notes pattern, the
   checklist for new features. Mandatory reading.
5. **`.claude/CLAUDE.md`** — build and discipline. CRITICAL: any `.cuh`
   edit → touch the instantiating `.cu` BEFORE the build (stale-kernel
   trap); MSBuild strictly VS2022 (not VS18); new files → vcxproj + filters;
   the pipeline description in CLAUDE.md is today's code, synchronized by
   your step 9.

## Execution frame

- Work in master with direct commits; each step of the §3 ladder is a
  separate commit, deletions are separate ones. **Push is the owner's**
  (decision 2026-07-14): the executor only commits.
- **The energy tail was handed to this same executor** (owner, 2026-07-14),
  in separate commits OUTSIDE the ladder: the IEEE comment at the axis
  grouping in exchange_phase.cuh — STRICTLY BEFORE steps 6–7; the energyledger
  seam leg — at a convenient moment (details — handoff §3).
- The gates of each step are in the §3 table; the definitions of "bit-for-bit
  ALL/plain" are under the table. Regenerating goldens is legal ONLY in
  step 4 (mech/tunnel, with an explanatory commit).
- The order of steps 5→6 is mandatory (tools migration BEFORE the bracket —
  the rationale is in the step 5 row).
- If a bit gate diverges at the re-binning (step 7) — do NOT fit it: a
  divergence = either a re-binning bug or an undeclared edge that must make
  it into the constitution. Stop and analyse.
- A deviation from the LETTER of the plan — flag to the owner immediately,
  with a rationale (model of the process — the E3 decisions in the
  energy worklog).
- Freedom of implementation (the shape of the Transition/group/activity-POD
  structures, the mechanics of wiring(), the order of λ-tick↔tunnel in the
  tail) — within the declarations of §2.8; the chosen variants are recorded
  in code comments.
- Perf measurements are not required (zero changes of kernel math), except
  the step 7 sanity check ("the number of launches per update did not
  change"). If a measurement is needed after all — only ncu Duration, ≥4
  runs (owner's rule).

## Special points of attention

- Step 1b: the ncu filters of bench.ps1 and kernel_bench_spec.md are
  hard-wired to the name `BuildVerletListOperation` — rename the kernel IN
  SYNC with them.
- Step 4 (tunnel → tail) is the only step with a behavioural delta against
  the goldens; go through the verification list §2.7c item by item.
- Step 6 is the largest mechanical one; the controller profile and the hand
  lifecycle are described in §2.5 (the canonical example).
- Keeping a worklog along the package is welcome (model —
  `docs/energy_e0_e5_worklog.md`).
