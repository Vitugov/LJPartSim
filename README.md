# LJPartSim

A 2D molecular-dynamics engine that runs entirely on the GPU (CUDA, C++20). It simulates
Lennard-Jones matter — gases, liquids, solids, rigid multi-site molecules — in a world that
has no fixed size: the part near the camera is simulated, the rest is stored and streamed
in and out. It is built as a DLL (`Sim.dll`) with a C API and is driven by a Unity client,
[ParticleCraft](https://github.com/Vitugov/ParticleCraft), or by the headless test
executable in this repository.

The engine was written as the simulation core of a game about machines made of real
matter. The game itself has moved to a different, field-based engine; this code is
published as it is.

![A rotating cloud of particles breaks into clumps that merge into one body](docs/media/gas_cloud.gif)

*A rotating cloud of 10 000 particles of one substance with self-gravity switched on.
Nothing is placed by hand: the cloud breaks into clumps and the clumps merge. This is the
"Gas cloud" scene of the ParticleCraft client, 400 000 integration steps. It is 2D
molecular dynamics, not astrophysics.*

![A furnace of bonded particles burns fuel and boils the water in two tanks above it](docs/media/boiler.gif)

*A boiler built of particles: the housing is about 2 100 bonded molecules, fuel comes in
from the left and oxidizer from the right, a spark in the middle starts the reaction
fuel + oxidizer → exhaust, the heat passes through the walls into 400 molecules of water
and the steam leaves through the openings in the roof. The "Boiler" scene of the
ParticleCraft client; 290 000 integration steps in ten seconds.*

## What it does

- **Lennard-Jones forces with Verlet-style pair lists** — a rare preparation phase builds
  compact neighbour records, a frequent narrow phase integrates (10 integration steps per
  update, leapfrog).
- **Unbounded streamed world.** Space is cut into 75×75 domains with a halo; a bounded
  "active set" of domains lives on the GPU, everything else is paged to disk (LZ4) and
  comes back when the camera returns. Two layers of domains can be stacked.
- **Compact data.** Positions are 16-bit fixed point relative to the domain; a neighbour
  record is 10 bits (six per 64-bit word); the hot kernels work in shared memory with
  window-local indices.
- **Rigid molecules** made of several Lennard-Jones sites and point charges.
- **Bonds** — stored pairs that make a solid a solid: a Morse well for bonded pairs blended
  with the plain Lennard-Jones well by a melting window, formation on freezing, rupture on
  stretch.
- **Long-range fields on a grid:** Coulomb and gravity.
- **Reactions**, **feed / sink / thermostat zones**, **energy accounting** (meters and a
  ledger), **mechanical bodies** (axes, pins, tunnels).
- **Determinism** of the base pipeline: integer fixed-point force accumulators and a fixed
  summation order give bit-identical runs, including across processes.
- **Interop with a renderer** through a lock-free triple buffer and D3D11 shared buffers;
  simulation and rendering run on separate threads and streams.
- No Thrust / CUB: scans, sorts and compactions are written for the data layout used here.
  Kernels are instantiated through a small C++20-concepts launch framework.

## Performance

Measured on this code on an NVIDIA GeForce RTX 4080 Laptop GPU (Windows, Release build,
FP32): pure Lennard-Jones at near-maximum density, static camera, no rendering. One update
is 10 integration steps. Every row is a timed run of 40 seconds or more, with the GPU
clock and board power logged throughout
([docs/measurements/2026-12-17](docs/measurements/2026-12-17/README.md)).

| Scene | Visible LJ sites | GPU during the run | ms per update | site-steps per second |
|---|---:|---|---:|---:|
| Water (1 site per molecule) | 811 440 | 1830 MHz, about 104 W | 6.08 | 1.33 billion |
| Benzene (6 sites per molecule) | 762 960 | 1830 MHz, about 104 W | 6.44 | 1.18 billion |
| Water | 811 440 | power-capped: about 1200 MHz, 55 W | 8.78 | 0.92 billion |
| Benzene | 762 960 | power-capped: about 1200 MHz, 55 W | 9.65 | 0.79 billion |
| Benzene, small scene | 95 040 | about 55 W, GPU not saturated | 1.57 | 0.61 billion |

A laptop does not hold its first seconds. In the quiet power profile used here the GPU
runs at 1830 MHz for about 45 seconds and then the platform caps its power at about 55 W;
both states are in the table, because a two-second benchmark would have shown only the
first one. The site counts are the molecules visible in the camera window; the engine
also integrates the domains just outside it, so the throughput figures are lower bounds.

`tools\time_steady.ps1` repeats the measurement and writes the clock and power log next
to the result.

## Repository layout

```
LJPartSim.sln
├── Sim/                 the engine DLL: physics kernels, kernel launch framework, C API
├── InfiniteGpuWorld/    static library: active set, paging, save / load of the streamed world
├── GCore/               header-only GPU / host utilities shared by the two above
├── SimTests/            test and benchmark executable (one scenario per file)
├── tools/               scripts: offline renderers for recorded scenes, profiling helpers
├── external/            third-party code (see THIRD_PARTY_NOTICES.md)
├── linux_build/         CMake build of the benchmark for Linux (currently out of date)
└── docs/                design documents, specifications, plans, worklogs — see docs/README.md
```

[CLAUDE.md](CLAUDE.md) is the project description that the coding agents work from. It is
also the most complete single overview of the architecture, the update pipeline, the build
and the test commands.

## Build

Requirements: Windows 10 / 11, Visual Studio 2022 (toolset v143), NVIDIA CUDA Toolkit 13.1
with its Visual Studio integration, an NVIDIA GPU (the project targets `sm_80`).

```
git clone --recurse-submodules https://github.com/Vitugov/LJPartSim.git
cd LJPartSim
"C:\Program Files\Microsoft Visual Studio\2022\Community\MSBuild\Current\Bin\MSBuild.exe" LJPartSim.sln /p:Configuration=Release /p:Platform=x64
```

Build the solution, not the individual projects. The binaries land in `x64\Release`.

## Run the tests

```
cd x64\Release
SimTests.exe            # prints the list of commands
SimTests.exe smoke      # the smoke set: save / load, determinism, bonds, mechanics, VRAM budget ...
```

Every scenario under `SimTests/scenarios` is a command of `SimTests.exe` (`determinism`,
`bondformation`, `energymeter`, `gears`, `steam`, `zones`, `demo`, ...). `starsystem` is
the headless stand of the self-gravity scenes shown above; it is not a pass / fail test.
`demo boiler <outdir>` builds and runs the boiler; its keys (firebox height, open flue,
roof openings, feed and spark timing) are listed at the top of the scene in
`SimTests/scenarios/demo_test.cu`, and `export=` writes it as a client blueprint.

## Using the engine from Unity

The client lives in a separate repository,
[ParticleCraft](https://github.com/Vitugov/ParticleCraft), and already contains a prebuilt
`Sim.dll`. If you rebuild the engine, three things have to be carried to the client by
hand, always together: `Sim.dll`, `Sim/SharedDefs/*.sdef` and `Sim/substances.json`.

## Known limitations

- NVIDIA only (CUDA), Windows only in practice: the Linux CMake file lists an older source
  layout and does not build as is.
- The world is two-dimensional.
- Video memory. The client states a budget and the engine refuses to start when the
  estimate does not fit. The estimate covers smooth camera motion; pages that have been
  evicted are released only when the next eviction starts, so several camera jumps in a row
  can exceed the budget (see `Sim/orchestration/init/vram_budget.h`). On Windows the driver
  may silently spill video memory into system memory instead of failing, which shows up as
  a slowdown.
- A molecule has at most 16 Lennard-Jones sites and 16 charges.
- A velocity limiter keeps the integration stable; the kinetic energy it clips is removed
  from the system.
- Comments in the code are a mix of English and Russian.
- The documents in `docs/` are working documents; some describe states of the code that
  have since changed. The source is the authority.

## History and how the code was written

The project began in September 2024 with CPU prototypes in Unity DOTS. The engine in this
repository was written from March 2025 to November 2026 in a private repository (about
1070 commits). This repository receives snapshots of that work, so its own history is
short.

The foundation — the data structures, almost all templates and the kernels written
through 2025 — was written by the author, partly with AI coding agents under line-by-line
control. From July 2026 the work moved to a specification-first process: the author and
an agent write a detailed specification (what must exist and how it must be built), and
agents implement it. Those specifications, task briefs and worklogs are kept in `docs/`.

## License

MIT — see [LICENSE](LICENSE). Third-party components and their licenses are listed in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

## Contact

Max Vitugov — <https://www.linkedin.com/in/max-vitugov>

Questions about the code are welcome as GitHub issues.
