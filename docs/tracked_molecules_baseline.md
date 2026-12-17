# Tracked Molecules — Step 1 ncu Baseline (molecules prep)

Baseline for the perf gate of `docs/tracked_molecules_design.md` §9
(step 8 gate: **ScatterMoleculesByChunks ≤ +25% Duration** vs this record —
+6 B/molecule both ways: 2 B `tracked_id` + 4 B `e_int`;
whole molecules prep reported informationally).

## Environment (pin — step 8 MUST reproduce it)

| | |
|---|---|
| Commit | `c5f9527` (master), clean full Rebuild (Release x64) |
| Scenario | `bench.ps1 -Substance water -Density 0.30 -Phase molecular_preparation -Runs 4 -Tag step1` |
| GPU | RTX 4080 Laptop, SM clock locked 1800 MHz (`nvidia-smi -lgc 1800`, NVML gate green) |
| ncu | 2025.4.1.0, `--set full`, NVTX range `molecular_preparation/` |
| Reports | `D:\Docs\Nsight\LjPartSim\water_d0.30__phase-molecular_preparation__step1__run{1..4}.ncu-rep` |

Density 0.30 = the practical engine density ceiling (Verlet 10-bit limit
~0.33) → worst-case bytes/molecule for the scatter. Grid (1, 2025, 1) —
2025 domains, per-domain blocks.

## Launch structure (must match in step 8)

Within one profiled `SimAPI_Update`, `molecules::PreparationPhase` executes
its 7-kernel sub-pipeline TWICE per call site (two-pass prep), at two call
sites (`WorldSim.prep` / `mol.prep.1` and `WorldSim.completion` /
`mol.prep.2`) → **4 instances of each kernel per update**. The scatter is
bimodal by pass (first pass ~107 µs, second ~53 µs — the second sorts an
almost-sorted layout), so the gate metric is the **per-update SUM of the 4
instances**, median over the 4 runs — not a per-instance median.

## Baseline numbers (Duration, µs, per-update sum of 4 instances)

| Kernel | R1 | R2 | R3 | R4 | **median** |
|---|---|---|---|---|---|
| MoleculesCleaningOperation | 475.6 | 477.2 | 418.4 | 424.0 | 449.8 |
| **ScatterMoleculesByChunksOperation** | 322.6 | 325.6 | 326.2 | 320.5 | **324.1** |
| CollectLeavingMoleculesOperation | 157.7 | 157.0 | 157.6 | 156.9 | 157.3 |
| BuildTransferDataOperation | 54.1 | 53.9 | 54.2 | 54.0 | 54.0 |
| BuildChunkHistogramOperation | 50.8 | 51.0 | 51.1 | 51.3 | 51.0 |
| BuildMoleculesIWOperation | 37.9 | 38.0 | 37.6 | 37.7 | 37.8 |
| TransferMoleculesOperation | 17.6 | 17.3 | 17.4 | 17.9 | 17.5 |
| **Whole molecules prep (all kernels)** | 1116.3 | 1119.9 | 1062.4 | 1062.3 | **1089.4** |

## Step 8 gate

**ScatterMoleculesByChunks per-update sum ≤ 324.1 × 1.25 = 405.1 µs**
(same scenario, same clock, same launch structure, clean rebuild, 4 runs,
median). Whole-prep delta is reported alongside, no hard gate.

## Step 8 result (2026-07-09, commit 39aa46f, clean full Rebuild) — PASS

Same pin, same launch structure (4×16 instances), clock 1800 MHz. Reports:
`water_d0.30__phase-molecular_preparation__step8__run{1..4}.ncu-rep`.

| Kernel | step-1 median | step-8 median | Δ |
|---|---|---|---|
| **ScatterMoleculesByChunksOperation** | **324.1** | **330.2** | **+1.9% (gate ≤ +25%: PASS)** |
| MoleculesCleaningOperation | 449.8 | 49.0 | −89% (step 6: accumulator wipe removed) |
| CollectLeavingMoleculesOperation | 157.3 | 157.1 | ±0 |
| BuildTransferDataOperation | 54.0 | 54.0 | ±0 |
| BuildChunkHistogramOperation | 51.0 | 51.0 | ±0 |
| BuildMoleculesIWOperation | 37.8 | 37.6 | ±0 |
| TransferMoleculesOperation | 17.5 | 17.4 | ±0 |
| **Whole molecules prep** | **1089.4** | **696.7** | **−36% (informational)** |

The +6 B/molecule carry (tracked_id + e_int through registers and transfer)
costs the scatter ~2%; the package NET-ACCELERATES the prep because the
Cleaning kernel no longer streams 12 B/slot of acceleration zeroes every
pass (the zeroing lives in the narrow loop now, where it replaced the
integrator's identical stores — the narrow loop cost is unchanged).
