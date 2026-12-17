# Full-update timing, 2026-12-17 — runs of 40 s and longer

What one `SimAPI_Update` (10 integration steps) costs on the published code when the run
is long enough for a laptop GPU to settle, and what the GPU clock and power did meanwhile.

## Conditions

- Engine code: the published snapshot. Only the timing command of `SimTests` differs
  (run length as a parameter, molecule count, per-chunk report).
- NVIDIA GeForce RTX 4080 Laptop GPU, driver 610.62, about 2.3 GB of video memory in use
  by other programs. Windows 11, Release x64, FP32.
- Laptop on AC power, **quiet power profile**. The GPU clock was not locked by hand; on
  this machine the SM clock tops out at 1830 MHz.
- Scene: uniform fill at 0.95 of the maximum fill density, temperature factor 5, no
  gravity, static camera, no rendering, pure Lennard-Jones. 200 warm-up updates.
- Command: `tools\time_steady.ps1` (wraps `SimTests.exe time <type> <timed> <sites> 200`
  and samples `nvidia-smi` every 500 ms).
- Site counts are the molecules visible in the camera window, read in a separate pass
  with a snapshot. The engine also integrates the domains just outside the window, so
  the site-steps-per-second figures are lower bounds.

## What happened

A long run goes through two GPU states. For about 45 seconds the GPU runs at full power;
then the platform caps the board power (clock event reason `0x4`, software power cap)
and the update takes about one and a half times longer.

| GPU state | SM clock | Board power | Temperature |
|---|---|---|---|
| full power | 1830 MHz in every sample | about 104 W | up to 79 °C |
| power-capped | 1170–1215 MHz | about 55 W | 73–75 °C |

| Scene | Visible LJ sites | GPU state | Timed | ms per update | site-steps per second | Files |
|---|---:|---|---:|---:|---:|---|
| Benzene (6 sites) | 762 960 | full power | 45 s | 6.44 | 1184 million | `benzene_800k_run1` (chunks 1–6 of 10) |
| Benzene (6 sites) | 762 960 | power-capped | 68 s | 9.65 | 790 million | `benzene_800k_run2` |
| Water (1 site) | 811 440 | full power | 43 s | 6.08 | 1334 million | `water_800k_run3_from_cool` |
| Water (1 site) | 811 440 | power-capped | 61 s | 8.78 | 924 million | `water_800k_run2` |
| Benzene (6 sites) | 95 040 | about 55 W, GPU not saturated | 47 s | 1.57 | 605 million | `benzene_100k_run1`, `benzene_100k_run2` |

Spread of ms per update over the ten chunks of a run: 0.5–1.6 % in the power-capped runs,
3.0 % in the full-power water run, 1.8–2.5 % in the small scene. In `benzene_800k_run1` the
cap arrives in chunk 7; chunks 1–6 are 6.42–6.46 ms and chunks 8–10 are 9.62–9.70 ms.

Each run has two files: `<name>.txt` is the output of the benchmark, `<name>_gpu.csv` is
the `nvidia-smi` log (clocks, power, temperature, utilization, clock event reasons).

## Limits of this measurement

- Each state is covered by one long run per scene (two for the small scene).
- The full-power state cannot be held longer than about 45 seconds in this power profile,
  so there is no multi-minute full-power number here.
- An earlier sweep, [`../../grid_size_benchmark.md`](../../grid_size_benchmark.md)
  (July 2026), timed two-second runs with the clock locked at 1830 MHz and counted
  molecules differently; its ms-per-update figures for the same scene targets are higher
  (8.48 ms benzene, 9.43 ms water). The hottest kernel was optimized after that sweep,
  which is the likely cause of the difference (author's note; not isolated here). The two
  are not a controlled comparison: the molecule count, the driver and the headless path
  (which no longer gathers a snapshot) differ as well.
