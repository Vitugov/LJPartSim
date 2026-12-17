# Autonomy Readiness Audit — 2026-10-22

Question: can agents take backlog cards and carry them to a verified
result without the owner's eyes on every step? Short answer: **the library side — yes;
the game client side — no, agents are blind there.** The backlog in §4 fixes that.

## 1. Library (LJPartSim / Sim.dll) — READY

- CLI build works (VS2022 MSBuild, `.sln`), documented traps (stale kernels after
  `.cuh` edits, VS18 MSBuild) are in CLAUDE.md and memory.
- `SimTests.exe smoke` — one command, ~24 child gates, aggregated exit code; plus
  determinism, goldens, energymeter. This is a real acceptance gate.
- Agents can "see" physics without Unity: SVG frame snapshots exist in
  `SimTests/scenarios/engine_test.cu` and `gears_test.cu`.
- Constraint: MSBuild strictly alone and one GPU — builds and GPU tests must be
  serialized (memory: build/run isolation). No enforcement exists yet.
- Hygiene: 37 untracked items in the working tree (old docs, reports, `nul`); harmless
  but noisy for agents reading `git status`.

## 2. Game client (ParticleCraft, Unity 6000.0.26f1, URP, D3D11) — NOT READY

### What exists
- Sandbox: menu, new-world form (substance, gravity, density, flow, temperature),
  bond demo, camera, render modes (molecules/atoms/velocity), layer views, bond lines.
- Tools: line/circle drawing (layer 0 only, no bonded spawn), delete rect,
  constant-active zones, thermo zones, heat brush, force hand.
- HUD (pause/play/step/speed limit), save/load slots, autosave.
- Blueprint editor: A2 data model + undo/redo with 26 EditMode tests; the editor screen
  itself is a stub (title + Back). A3/A4, B, C, D blocks missing.

### Gaps that matter for the first editor milestone
| Gap | Why it matters |
|---|---|
| Mech v2 API bound but **no client code at all** | axes/pins/drives are the core of machines |
| Bonded spawn only in the demo; drawer = layer 0 | solids and two-layer machines cannot be authored |
| Blueprint B/C/D missing | no editor, no launch |
| `SetTemperatureMonitoring` / `GetDomainTemperatures` bound, unused | the temperature overlay has a starting point |
| No GPU / DLL check at startup; `OnEnable` calls the DLL without try/catch | non-NVIDIA users crash before the menu |
| No DLL↔C# version handshake; DLL + `SpawnStatus` mirrored by hand | silent ABI drift when agents change the library |

### Verification loop — the blocker
- **No CI, no batchmode scripts, no BuildPipeline code, no PlayMode tests**, nothing
  that exercises the DLL from Unity.
- Licensing: the Unity Hub is logged in and the entitlement log shows
  `com.unity.editor.headless` **granted** under Unity Personal (2026-10-22). The earlier
  memory note "batchmode does not work without a logged-in Hub" is therefore likely
  resolved while the Hub runs — **not yet tested**.
- Practical blocker: the owner keeps the project open in the Editor (Unity.exe running
  during this audit); Unity locks a project to one instance, so batchmode on the same
  folder fails.
- `ParticleCraft/Build/` is a stale July manual build (old Sim.dll, DoNotShip folders).
- 10 untracked `.meta` files for the Blueprint scripts — must be committed (GUIDs).

## 3. Options for the Unity verification loop

| Option | How | Pros | Cons |
|---|---|---|---|
| **A. Mirror project + batchmode** | a second checkout of ParticleCraft (own `Library/`), synced from git; agents run `Unity.exe -batchmode -projectPath <mirror> -runTests` and `-executeMethod` | works while the owner's Editor is open; no third-party code | disk + first import time; must stay in sync (git pull before each run) |
| **B. MCP bridge into the open Editor** | a community Unity-MCP package lets agents compile, enter play mode, read console, screenshot | sees exactly what the owner sees | third-party package in the project; agents and owner fight over one Editor |
| **C. Player harness** | a dev player build with `-scenario <name> -screenshot <path> -quit` command-line mode | tests the real shipping binary incl. CUDA–D3D11 interop | needs A for building; slower per iteration |

**Recommendation: A + C.** A for compile + EditMode/PlayMode tests on every client
card; C for the "did it come alive" check (a scripted scenario → screenshot set the
owner can skim in the daily report). B only if A proves too slow.

## 4. Backlog (proposed cards)

1. **Unity batchmode smoke** — create the mirror checkout; prove `-batchmode -runTests`
   runs the 26 Blueprint tests headless with the Hub logged in. *Gate: exit code 0 +
   test XML.*
2. **Player harness** — command-line scenario mode in the client (load scenario, run N
   frames, save PNGs, quit) + a batchmode build script. *Gate: two PNGs of the bond demo
   produced unattended.*
3. **Startup guard** — GPU/DLL check with a readable message instead of a crash;
   `SimAPI_GetLibraryVersion` handshake (library + C# constant). *Gate: renamed DLL →
   message, not crash.*
4. **Build/test lock** — one lock for MSBuild, Unity batchmode and GPU-heavy SimTests.
   *Gate: two concurrent requests serialize.*
5. **Card + daily report formats** — `docs/backlog/` card template (goal, acceptance
   command, files, out of scope) and the end-of-day report template.
6. **Master-task workflow** — consumes cards in order, runs each card's gate, commits
   per card, stops on the first red gate, writes the daily report.
7. **Hygiene** — commit the Blueprint `.meta` files; clear or ignore the 37 untracked
   LJPartSim items; drop the stale `Build/` folder from consideration.

Owner-only items: keep the Unity Hub logged in on this machine; decide whether the
mirror checkout may live next to the main project; allow the commits in card 7.

## 5. First look at the next milestone

Editor v1 B → C → D (view, tools, launch) · bonded and two-layer drawing · minimal mech
tooling (axis/pin on a selected body) · node generators (plate, cylinder+piston, shaft,
gear) · temperature + strain overlays · 3 problem challenges with bench scoring.
