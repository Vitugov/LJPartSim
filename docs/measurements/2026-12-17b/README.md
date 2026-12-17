# Cost of rebuilding bond addresses, 2026-12-17

What the per-update rebuild of bond addresses costs on the published code: building the
tag dictionaries and resolving the bond records. A second, smaller question was added the
same evening: what the molecule re-sort costs without bonds.

The method was written down before the runs: the question, the scene, the statistic, and
which outcome would change the wording.

## Conditions

- Engine code: the published snapshot, Release x64, FP32.
- NVIDIA GeForce RTX 4080 Laptop GPU, driver 610.62, about 2.3 GB of video memory in use
  by other programs. Windows 11, AC power, quiet power profile, GPU clock not locked.
  Before the runs the GPU was idle at 58 °C. The clock during the profiled region was not
  logged (a run lasts a few seconds).
- Tool: Nsight Compute 2025.4.1,
  `ncu --profile-from-start off --metrics gpu__time_duration.sum --csv`, no kernel filter.
- One update is 10 integration steps. The scenarios warm up outside the profiled region.

## Scene

`SimTests.exe ncubond 500000 5 0 1`: a cold Water lattice (one site per molecule) at the
Lennard-Jones minimum, bonded to its lattice neighbours.

- 471 040 molecules, 2 652 160 live half-records (1 326 080 bonds);
- 1024 domains, one block per domain (launch grid `(1, 1024, 1)`);
- 5 profiled updates per run, 4 runs: `bonded_run0.csv` ... `bonded_run3.csv`.

## Result

Median of 20 launches (4 runs x 5 updates), microseconds per launch; minimum and maximum
in brackets.

| Kernel | What it does | Launches per update | us per launch |
|---|---|---:|---:|
| `BondDictionaryBuildOperation` | builds the dictionary "tag -> window molecule" | 1 | 137.0 (136.6-141.7) |
| `BondMutualMarkOperation` | mutuality check: finds the partner and looks for the mirror record | 1 | 225.0 (222.0-230.0) |
| `BondMutualApplyOperation` | applies the marks of the check | 1 | 6.2 (6.1-6.4) |
| `BondResolveFusedOperation` | resolve: dictionary lookup, cut, sort, pair-list emission | 1 | 383.2 (381.3-388.3) |
| **The whole address rebuild** | sum of the four rows | | **about 751** |

For scale, from the same runs:

| Kernel | Launches per update | us per launch | us per update |
|---|---:|---:|---:|
| `BondRowScatterOperation` - bond rows follow the molecule re-sort | 2 | 532.2 (525.4-1100.3) | about 1064 |
| `BuildBasePairListOperation` - the ordinary neighbour list | 1 | 527.1 (525.6-1074.4) | about 527 |
| `BondInteractionOperation` - the force kernel (bond-aware variant) | 10 | 312.1 (310.5-320.5) | about 3121 |
| All kernels of one update, sum of durations | | | 7187; 7599; 7447; 7191 (per run) |

Shares, computed inside the same runs: the address rebuild is about 10% of the summed
kernel time of an update (751 of 7190-7600 us); building the dictionaries alone is about
2%; moving the bond rows on re-sort is about 14%; the force kernel is about 42%.

## Addendum: the re-sort without bonds

Two more runs, a few seconds each:

- **A** - the same lattice in a bond-enabled world that holds no bonds:
  `SimTests.exe ncubond 500000 5 0 0` (471 040 molecules, 0 half-records, 1024 domains,
  5 updates; `bond_world_no_bonds.csv`).
- **B** - an ordinary world without bonds: `SimTests.exe ncufull 3` (Water, target of one
  million sites, 2116 domains, two layers, one update; `plain_world.csv`). The scene has a
  different size, so compare per domain only.

Microseconds per launch (median; in run B, the single launch of the front layer):

| Kernel | Bonded (1024 domains) | Bonds enabled, no bonds (1024 domains) | No bonds at all (2116 domains) |
|---|---:|---:|---:|
| `ScatterMoleculesByChunksOperation` - the molecule re-sort | 85.8 | 85.9 | 198.0 |
| `BuildChunkHistogramOperation` | 16.5 | 15.6 | 27.6 |
| `PrepareTransferOperation` | 16.5 | 17.1 | 31.9 |
| `TransferMoleculesOperation` | 3.6 | 3.5 | 4.0 |
| **The molecule re-sort chain, one pass** | **about 122** | **about 122** | **about 262** |
| `BondRowScatterOperation` - bond rows follow the re-sort | 532.2 | 192.4 | not launched |
| `BondDictionaryBuildOperation` | 137.0 | 137.2 | not launched |
| `BondMutualMarkOperation` | 225.0 | 16.5 | not launched |
| `BondResolveFusedOperation` | 383.2 | 25.5 | not launched |

What the runs show:

- The molecule re-sort costs the same with and without bonds: 86 us per launch on 1024
  domains, 198 us on 2116 domains, that is 0.084 and 0.094 us per domain.
- Moving the bond rows is a separate kernel and costs more than the re-sort itself: 532 us
  with full rows, 192 us with empty rows. So about 190 us is a fixed part that does not
  depend on the number of bonds, and about 340 us is the payload of the rows. This kernel
  is an obvious candidate for optimization; nothing was changed here.
- The dictionary costs the same for any number of bonds (137 us): molecules carry tags
  whether or not they are bonded.

## Limits

- The summed kernel time under the profiler is not the wall-clock time of an update: it
  excludes CPU work, copies and the profiler's own overhead. Shares are computed inside
  one run.
- One scene: single-site molecules, a cold lattice, full domains. Multi-site molecules,
  hot matter and partly filled domains were not measured.
- The number of molecules in one window (a domain plus its halo) is not reported by the
  tool. 471 040 / 1024 gives 460 molecules per 75 x 75 A domain, so a window holds on the
  order of a thousand molecules; this is an estimate.
- Run B is a single update of a different scene.
- `BondRowScatterOperation` and `BuildBasePairListOperation` each show two outliers near
  1100 us; the cause was not investigated.
- In the CSV files the thousands separators of the metric values were removed and the
  line naming the local executable path was dropped; nothing else was changed.

`summarize_ncu.py` prints the per-kernel summary:

```
python summarize_ncu.py bonded_run0.csv bonded_run1.csv bonded_run2.csv bonded_run3.csv --match Bond
```
