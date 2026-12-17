# Handoff No. 3: hunt for the residual drift of bond worlds (ε machinery)

Date: 2026-08-05. Previous handoffs: docs/exchange_stale_leak_handoff.md
(closed — the leak was killed by rotation, see §6c there). Owner: the residual of 48 %/hour
is NOT acceptable — the hunt continues. Stack: ~24 commits f7ffba8..02d787a,
NOT pushed.

## 1. WHAT IS ALREADY FIXED (do not reopen!)

1. **f7ffba8** — retyped the bond-kernel wall ε_B→ε_wall: 57·ε_B left the
   dt budget (×1.79 margin on ε_B); the δ of events = pure Morse.
2. **5ce7c93 + f1298a4** — cutoff 2σ→2.5σ, taper [2.1σ, 2.5σ], floor
   ALPHA_BAR_MIN → 1.0 (qualitative, not a guard).
3. **7bba7ca** — float2 staging of bond-kernel positions: the quantum pump of the
   int16 grid is KILLED (a piecewise-constant field is non-conservative for bonded
   DOF; an isolated pair is conservative — 1D). The anti-pump tripwire lives
   in bondstorage-B (mean e_int < 100 for a cold lattice). int16 remained for
   the renderer/lists/plane — the plane is bit-exact.
4. **cf1c1ea** — ROTATION of the narrow cycle [Couple→Consume→Zero→Accumulate]×10:
   the update ends with a force pass over the final x(t), the boundary
   accumulators = exact a(x(t)) → the exchanger's sync formula became exact WITHOUT
   changing its code. The X1/X2 leak (stale-sync) is killed; the exchanger is now a
   DAMPER (β→0 makes drift worse, not better). Goldens regenerated,
   saveloadeq proved the persistence of accumulators-as-state.
5. Falsified and rolled back (do not repeat): the expm1 form of Morse (3ecf7cb —
   the noise was not float; the form is expensive), the "anchor back at t−dt" and "anchor at half-step"
   (handoff No. 2 §6a/6b — the harm ∝ the square of the lag |t_velocity − t_axis|).
6. The lattice σ-strain (spawn on float-σ versus the force's r_e on the int8-quantized
   σ_half) — explained; the snap-σ knob in the stand cures stationary v0 floors
   to zero, but at live T it is cosmetic. The σ-per-site recipe is an option of the passports.
7. The exchange booking is EXACT (integer, §3.3) — do not touch. Do not bring back the sign rule
   (archive E3–E5: it was a pump of +8.7%/hour).

## 2. CURRENT STATE: the law of the residual and the suspect

**The law (separation matrix 02d787a, window 10000, seeds)**: drift ≈
h(ε) × budget, where budget = (2ᾱ²ε_B + 57ε_M)·dt²/(μσ²):
- at fixed ε=16700: ᾱ 6/4/2.5/1.5 → 65/35/4/16 %kick/360k — the drift follows
  the budget, ᾱ is NOT toxic (a slight rise at 1.5 is an open tail);
- at EQUAL budget: ε×36 → ×37 (a10 309±17 vs eb2000 ~8); ε×5.76 → ×17
  (diag16k 1098±41 vs eb16700 48±5) — h is superlinear (exponent 1.0–1.7);
- the β curve = a shallow U: **β=0.05 → 22±5 (3 seeds) versus 48–65 at β=0.5** —
  minus 60% by tuning (cost: thermalization τ ∝1/β, ×10; the owner's decision);
- **the honest floor of the physics** (kicked float64 reference, tools/bond_pump_necropsy_v2.py):
  2.3/6.8/4.8 %kick/360k for eb2000/eb16700/a10 — WITHOUT ε dependence.
  Everything above that (×10–140) = MACHINERY, scaling with ε at fixed budget.

**SUSPECT No. 1 — the weight machinery (1−liq)**: the only place of the
bond path that works with U-scale quantities (∝ε_B): the latch/blend
(1_liq_bake_operation, prices s_sum ∝ ε_B) and the force weight w_pair. DEADBAND=4
liq quanta (bond_wca_config) by construction permits UNBOOKED movement of the
weight; 1 quantum = 1.5e-5 of the weight × |U|≈ε → ≈1.1 u/bond at ε=72k —
parametric pumping of the right scale. In a cold world (e ≪ windows,
f(e)=0) liq must be identically zero.

**PROBE No. 1 (next step, not done)**: a census of the liq plane at the end of
a cold run (a10 class). A nonzero quantum = caught red-handed.
Implementation: a dump of liq (bond workspace) or a count of nonzeros in the stand.
**Spare probes**: (а) BOND_BAND_FRACTION = 0 — a READY test mode
"no band at all, Ф4 behavior byte-for-byte" (a constant in
bond_wca_config.h) — if the residual goes away, the band/latch are convicted; (б) the melting
window in the stand passport even higher ({1e6, 1.5e6}) — if the residual depends
on the distance to the window, the f(e) arithmetic is convicted; (в) the kicked model v2 can
be extended with any ingredients of the machinery (see §3).

## 3. TOOLS AND METHODS (the main point of this handoff)

**bonddrift** (`SimTests.exe bonddrift [updates] [tag1,tag2,...]` from
x64/Release; filter = comma-separated tag substrings):
- ~60 legs; per-leg knobs in the Leg struct (bonddrift_test.cu): eps_b,
  mass_scale, v0 (0 = stationary floor), sigma, abar, beta, cols/rows
  (2×1 pair … 24×24 standard), sync (0 = sync frame OFF), snap (1 = σ at
  the int8 site), seed_off (seed replica of the kick).
- Units: %kick/360k = % of the injected kinetics per nominal hour (360000 updates).
- **Resolution passport of the instrument**: window 2500 → ±50 %kick/360k; window 10000 →
  ±10–20. ANY claim below ±50 requires a window of 10000 AND ≥2 seed replicas —
  the lesson of the β zigzag (single trajectories give false structures with sign
  changes).
- Methods worked out on this hunt: β twins (β=0.001 vs 0.5);
  sync-OFF legs; a single-domain body (seams); bisection down to the minimal rocking
  system (2×1/3×1/…); snap-σ; the separation matrix (fixed ε × a sweep of ᾱ —
  diagonals εᾱ²=const CONFOUND ε and ᾱ, do not repeat this mistake);
  stationarity check = slopes of window halves; decomposition by the meter
  columns (kin/e_buf/u_lj from test_out/bd_<leg>_meter.txt, the format is in the file
  header; E_total = kin+rot+e_buf·2⁻⁷+e_chem+u_ext+u_lj+…, all ×2⁻²⁴ except
  e_buf; closed drift = Δ(E_total) − Δ(sources)).
- Raw meters of each leg: test_out/bd_<leg>_meter.txt (stride 10).

**tools/bond_pump_necropsy_v2.py** — an offline float64 reference (vectorized
numpy, 24×24 hex, any ε/ᾱ/σ, kick v0 + settle, precision modes
f64/f32/i32/ff32). METHOD: run any hypothesis about a mechanism first
here (minutes, no GPU): reproduced → the physics/ingredient is caught; not → look
in the machinery that is absent from the model (exchanger, latch, lists, preps).
This is how float32 positions, float32 forces, the int32 idea were justified, and how
the honest floor of the physics was established.

**betascan 4000** — a reference of a soft LJ world (ε_M=40, no bonds); prod points
β=0.25/0.5/1.0 → +0.20/+0.47/+1.06 %/hour — a regression gate for any edits
of the exchange.

**Gates**: smoke 24/24 (incl. the anti-pump tripwire bondstorage-B), goldens
d0_star/mech_tunnel/react_energy (plane bit-exact), saveloadeq, NVE bars of
energymeter nve, bondformation/bondlatch anchors (a bitwise change of the physics →
recalibration is legitimate, fitting the scene is not).

**Build**: VS2022 MSBuild FROM THE REPO ROOT (from x64/Release msbuild silently
fails with MSB1009 and the smoke runs a stale binary — a trap hit twice in the session);
a .cuh edit → touch world_simulation_manager.cu + the bond test .cu files.

## 4. Owner's rules (fixed)

- Pipeline permutations (the ring, the position of X) — only with the owner.
- Do not fit the tests; seed replicas are mandatory; prove before machinery.
- β=0.05 as the prod setting — the owner's decision (do not apply on your own).
- The residual of 48 %/hour is NOT accepted — the target level = the honest floor (~7).
