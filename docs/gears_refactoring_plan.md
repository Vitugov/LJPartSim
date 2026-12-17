# Gear stand refactoring plan (`SimTests/scenarios/gears_test.cu`)

Date set: 2026-08-08. The owner approved the plan in full; decisions on the
disputed points are fixed below and are NOT subject to revision by the executor.

## 0. Context for the executor

- File: `SimTests/scenarios/gears_test.cu` (+ `gears_test.h`), ~4260 lines,
  the only `gears` command in `SimTests/main.cpp`. History: commits
  `5f58846..1e41ab8` (6 commits, all in master).
- This is an EXPERIMENTAL STAND, not production: its value = the geometry solvers,
  the wheel builders and reproducible runs. The sections grew by copy-paste — the goal
  of the refactoring is to remove duplicates of INFRASTRUCTURE while preserving the property "one section =
  one self-contained experiment".
- The full subject reference (wheel passports, laws, the strength catalog) is
  in the project memory, file `project_gears.md`. Read it for "why" questions.
- Target size: ~2200–2400 lines with unchanged functionality.

## 1. THE MAIN SAFETY TOOL: determinism

All stand runs are reproducible bit-for-bit on one machine/binary.
Regression = VERBATIM comparison of outputs. Protocol:

1. BEFORE the first change take the references (from `x64\Release`):
   ```
   SimTests.exe gears square 800   > ref_square.txt
   SimTests.exe gears hex7         > ref_hex7.txt
   SimTests.exe gears sqpair       > ref_sqpair.txt
   SimTests.exe gears hexpair      > ref_hexpair.txt
   SimTests.exe gears dyno 3       > ref_dyno3.txt
   SimTests.exe gears dyno 7       > ref_dyno7.txt
   SimTests.exe gears cam          > ref_cam.txt
   SimTests.exe gears mono         > ref_mono.txt
   SimTests.exe gears six 300      > ref_six.txt
   SimTests.exe gears hexa 300     > ref_hexa.txt
   ```
2. After EVERY step — rerun and compare, filtering out only the lines
   `[snap]` (the paths contain timestamps) and the line `SimTests BUILD:`. ALL other
   lines, including every digit of every table, must match verbatim.
   A discrepancy in a single digit = a step error, roll back / investigate.
3. Exception: steps that CHANGE the output by definition (removing sections,
   renaming dyno pairs) — for them record a new reference, and compare the old
   sections the old way.

## 2. Owner decisions (fixed, not up for discussion)

- `build_square_wheel`: only ONE tooth ring remains — v1 (single teeth, 30° pitch,
  radii 22.45/23.80). Remove the `teeth_mode` parameter entirely together with
  the v2 and v3 branches and the `square_tooth_radius()` helper. The square wheel stays
  in the stand "for the history of pairs" (sqpair works only with v1).
- DELETE the `lat12` and `mono12` sections (the negative results are documented
  in the git history and the project memory). Keep `draw`/`fill`/`six`/`hexa`/`hex19`.
- Keep 6T as it is (the worker only with a welded trefoil — the knowledge is
  recorded, change nothing).
- The strength catalog numbers are lower bounds; do not change the dyno protocol.

## 3. Steps (each = a separate commit, after each — compare against the references)

### Р1. Unified wheel builders + registry

Currently mono-24T is built 4 times (inline in `section_mono`, `section_sqpair`,
`section_hexpair` + `build_mono24_wheel`), cam-24T — 2 times (inline in
`section_cam` + `build_cam24_wheel`). Do:

- Replace all inline copies with calls to the existing builders
  `build_mono24_wheel(cx, cy, &tip)` / `build_cam24_wheel(cx, cy, folk)`.
  ATTENTION: the inline copies in mono/cam print intermediate lines (`24T
  stretched: ...`, `props: ...`, `folk rim link: ...`) — move these prints
  into the builders under a `verbose` flag (false by default), so that the reference outputs of
  mono/cam match verbatim. Check ESPECIALLY carefully: build_cam24_wheel
  currently does NOT print the folk rim link line, while section_cam does.
- Introduce a registry of passports:
  ```cpp
  struct WheelSpec {
      const char* name;
      double tip_radius;        // A, for the seating D = tipA + tipB
      int    teeth;
      int    hub_type;          // G_ROTOR / G_ROTOR3 / G_ROTOR_W / G_ROTOR_D
      double hub_theta0;
      double hub_gain_cap;      // stability ceiling of the drive/brake
      double rim_rmax;          // r_max for mean_rim_delta (own rim)
  };
  ```
  and passport functions next to the builders. Switch the dyno dispatcher from a manual
  switch to pairs of specs.

### Р2. Unified pair-ramp runner

The skeleton "ω ladder → censuses every 100 → mean_rim_delta of both → table →
wander/rupture gates" is repeated ~6 times (`spin`, `pair`, `sixspin`, `cam`,
`mono`, `sqpair`, `hexpair`). Extract:

```cpp
struct RampSpec {
    int rotor_id; double cx_drv, cx_brk, cy;
    double drv_rmax, brk_rmax;
    double ratio_nom;            // -0.5 / -2.0 / -1.0
    double omega_max; int steps, hold; double gain;
    const char* tag;             // prefix of the print and of the SVG
    long long birth_halves;      // for the rupture gate
};
int run_pair_ramp(const RampSpec&, double& th_drv, double& th_brk);
```

The sections remain thin scenarios: assemble the pair → RampSpec → runner →
their own final gates/prints. Keep the table format BYTE-FOR-BYTE (the headers
`omega* om_rot... ratio mesh_deg rev bonds`, the formats %8.3f etc. copy
from the current code) — otherwise the reference comparison will not pass.

### Р3. Measurement helpers

- `spawn_wheel(const GearBuild&, hub parameters) -> {ok, rotor_id}` — spawn,
  batch check, AddMechBody (repeated ~12 times at ~20 lines each).
- `verify_graph(const Census&, designed)` — check halves == 2*designed.
- `tooth_telemetry(...)` — a table of tooth radii/angles/pitches (currently
  twice: sqpair, hexpair; keep the print formats verbatim).
- `shape_residual_free(...)` — the Kabsch metric of a free body (CoM + rotation,
  currently twice: hex7, hex19).
- `snap_prefix(name)` — time stamp + out_path (everywhere 5 lines each).

### Р4. Splitting the file

- `SimTests/scenarios/gears_wheels.cuh` — geometry solvers + builders +
  the WheelSpec registry (build_gear, assemble_gear + prelude, square, hex7,
  mono24, cam24, catalog_json and the sigma solvers).
- `SimTests/scenarios/gears_measure.cuh` — Census, mean_rim_delta,
  wheel_residual, telemetry, the SVG writer, the Р3 helpers.
- `gears_test.cu` — only the scenario sections + RunGears.
- MANDATORY: register the new files in `SimTests.vcxproj`
  (`<ClInclude>`) and `SimTests.vcxproj.filters` (the `scenarios` filter).
- BUILD RULE: after editing a .cuh the instantiating .cu MUST be touched
  (`gears_test.cu`) before Build — otherwise stale kernels (a hard project rule).

### Р5. Deletions

- `section_lat12` entirely + the `lat12` mode in RunGears.
- `section_mono12` entirely + the `mono12` mode.
- The teeth_mode 2/3 branches of `build_square_wheel` (+ `square_tooth_radius`),
  the teeth argument of the `square`/`sqpair` modes in RunGears; from dyno remove the
  square-v3 pair (renumber: 0 hex7B×mono24, 1 square×mono24,
  2 classic×mono24, 3 classic×factory24, 4 classic×folk24, 5 classic×6T,
  6 mono24→hex7B; update NAMES and the dispatcher comment).
- After Р5 take NEW references of the affected commands and attach to the commit
  a message saying which outputs changed and why.

## 4. Order and discipline

- Sequence: Р1 → Р2 → Р3 → Р4 → Р5 (Р4 may be swapped with
  Р5). One step = one commit in master, messages in Russian in the style of
  the previous ones (`git log --oneline -- SimTests/scenarios/gears_test.cu`).
  No Co-Authored-By trailers. Do not push without the owner's command.
- Build: `& "C:\Program Files\Microsoft Visual Studio\2022\Community\
  MSBuild\Current\Bin\MSBuild.exe" LJPartSim.sln /p:Configuration=Release
  /p:Platform=x64 /t:Build` (NOT vswhere/VS18; NOT /t:Rebuild).
- Runs from `x64\Release`. Touch nothing outside `SimTests/scenarios/gears_test.*`,
  `SimTests/main.cpp` (if needed) and vcxproj/filters —
  the engine (Sim/, InfiniteGpuWorld/, GCore/) is out of scope.
- If any step requires changing the NUMBERS in the output (not the formatting) —
  STOP, this is an error of understanding: the refactoring must be behaviourally
  identical everywhere except the explicitly stated Р5 deletions.

## 5. Known pitfalls (inherited, do not fix, just do not trip over them)

- PowerShell 5.1: the quotes `"` inside a here-string of commit messages break
  git commit — do not use them.
- Cyrillic in the file: the file is UTF-8; do not run it through Get-Content/Set-Content
  without an explicit -Encoding utf8.
- Optimistic spawn statuses: the correctness of a batch is checked by the census
  (halves == 2*designed), this is already built into the sections/helpers.
- Hub gain ceilings: trefoil ~0.9M, 13-site ones ~7M; SetMechDrive
  returns 0 on exceeding — the return value MUST BE CHECKED (already checked).
- In `build_hex7_wheel`/`build_square_wheel` the bond predicate excludes
  G_TOOTH×G_TOOTH pairs (the law of tooth independence), while the cap bonds and
  the inter-tooth bonds of the hoop go in an explicit list — do NOT "simplify".
