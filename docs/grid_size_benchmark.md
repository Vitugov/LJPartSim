# Domain Grid-Size Benchmark

Throughput sweep comparing domain chunk-grid configurations (6×6 / 5×5 / 4×4,
chunk size fixed at 12.5 units) to inform the LJ-density-limit decision.

## Methodology

- **Hardware:** NVIDIA GeForce RTX 4080 Laptop GPU (sm_89), Release build, FP32, `--use_fast_math`.
- **Substances:** Benzene (type 5, 6 LJ sites/molecule) and Water (type 3, σ=3.0, 1 site).
- **Fill:** Uniform fill, hexagonal lattice, `temperatureFactor = 5`, `gravity = 0`.
- **Density:** per-substance `ρ_max = 2 / (√3 · spacing²)` where `spacing = SimAPI_GetMoleculeSpacing(type)`.
  - Benzene: spacing = 6.9475 → ρ_max = 0.023923 mol/unit²
  - Water:   spacing = 3.36739 → ρ_max = 0.101832 mol/unit²
- **Two density regimes:**
  - **A (near-max):** ρ = 0.95 · ρ_max for every count.
  - **B (% ramp, constant fill area):** ρ = pct · ρ_max with pct = 10/20/30/50/80 % paired
    with the site target 100k/200k/300k/500k/800k. By construction the fill area is constant
    across the ramp.
- **Counts are LJ-SITE targets** (not molecule counts): molecules = sites / sites_per_molecule.
  So Benzene runs 6× fewer molecules than Water at the same site target — equal LJ-force work
  (the bottleneck), and a fair cross-substance comparison. This also keeps every config under
  the ~6000-active-domain ceiling (see Notes).
- **Measurement:** `viewport = √(molecules / ρ)`, 50 warmup + 200 timed `SimAPI_Update()` calls,
  10 narrow-phase integration iterations per Update. `molecules` = actual reported visible count
  (overshoots the target slightly because the viewport rounds to whole domains).
- **Metrics:** `ms/update` (lower = better), `Msite-steps/s` = molecules · sites · 10 · timed / s.

---

## 6×6 (current configuration, 75×75 domain)

### Benzene (6 sites/molecule)

| Site target | Regime | Molecules | Actual sites | ms/update | Msite-steps/s |
|------------:|:------:|----------:|-------------:|----------:|--------------:|
| 100k | A | 17 280  | 103 680 | 1.95 | 531 |
| 200k | A | 38 880  | 233 280 | 2.73 | 853 |
| 300k | A | 48 000  | 288 000 | 3.29 | 875 |
| 500k | A | 81 120  | 486 720 | 5.07 | 960 |
| 800k | A | 138 720 | 832 320 | 8.48 | 981 |
| 100k | B | 11 664  | 69 984  | 1.66 | 421 |
| 200k | B | 25 920  | 155 520 | 2.44 | 637 |
| 300k | B | 38 880  | 233 280 | 2.96 | 787 |
| 500k | B | 72 576  | 435 456 | 4.26 | 1023 |
| 800k | B | 128 304 | 769 824 | 8.53 | 902 |

### Water (1 site/molecule, σ=3.0)

| Site target | Regime | Molecules | Actual sites | ms/update | Msite-steps/s |
|------------:|:------:|----------:|-------------:|----------:|--------------:|
| 100k | A | 112 112 | 112 112 | 1.45 | 775 |
| 200k | A | 228 800 | 228 800 | 2.35 | 974 |
| 300k | A | 329 472 | 329 472 | 3.09 | 1067 |
| 500k | A | 585 728 | 585 728 | 5.72 | 1023 |
| 800k | A | 915 200 | 915 200 | 9.43 | 970 |
| 100k | B | 98 784  | 98 784  | 2.12 | 467 |
| 200k | B | 194 040 | 194 040 | 2.66 | 730 |
| 300k | B | 296 352 | 296 352 | 2.97 | 997 |
| 500k | B | 536 256 | 536 256 | 4.65 | 1154 |
| 800k | B | 846 720 | 846 720 | 7.00 | 1209 |

---

## 5×5 (62.5×62.5 domain)

_pending_

## 4×4 (50×50 domain)

_pending_

---

## Notes

- **>6000 active-domain ceiling:** there is a latent limit (~5575 works, ~6188 returns 0 visible
  molecules silently, independent of `ACTIVE_DOMAINS_MAX_COUNT`). Site-aligning the counts keeps
  every config well under it (max ~1750 domains on 6×6). Tracked as a separate task.
- `ACTIVE_DOMAINS_MAX_COUNT` is at its stock 8192 for all runs (no override needed after site-alignment).
