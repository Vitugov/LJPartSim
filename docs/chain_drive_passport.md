# Chain drive passport (R2 toothed chain)

Status 2026-11-09: works on the stand (1:1, full brake ladder, τ 1.19 ε_B), shipped to
the editor as a blueprint + a part on the 23 materials. Owner's idea; built in
`SimTests/scenarios/gears_test.cu` (`section_chain`, `build_chain_r2`,
`section_exportchain`). History and numbers: `docs/steam_engine_worklog.md` §7–8.

## 1. What a chain is here

A closed loop of ONE substance. Per tooth: a rigid six-molecule cell hanging from the
backbone — three backbone molecules `b-`, `b0`, `b+` one link apart, two necks under the
base gaps, one tip under the necks (a triangular-lattice patch; every molecule on ≥ 2
bonds) — and ONE free link `b+(i) — b-(i+1)` to the next cell. The free link's two ends
are the hinges. Three links of backbone per tooth; the tip seats between the two V
molecules that flank a sprocket hollow, level with the sprocket tips, ±1.2 Å of play.

Why this shape (the failed variants, same worklog): a tip on one bond is a pendulum and
climbs out (R1, R4); a neck pair resting on the sprocket tips locks only ~2 Å deep and
hops (R5); a smooth belt without teeth slips, adhesion friction is nil (§7).

## 2. The one number to solve: the chain sigma

The free link must exactly span the gap between consecutive cells when the tips sit in
consecutive hollows of the sprocket (pitch angle θ = 360°/N):

```
L      = 2^(1/6) · σ_chain                   link
h      = L · √3 / 2
r_seat = nest of a σ_chain molecule on the two V molecules flanking a hollow
r_mid  = r_seat + 2 h                        backbone (b0) radius
r_b    = hypot(r_mid, L),  β = atan(L / r_mid)
2 · r_b · sin(θ/2 − β) = L                   ← solve for σ_chain (bisection)
```

Because the cell is rigid and 2 L wide, the solution depends on the sprocket SIZE: a chain
solved for one hollow pitch does not fit another. Values for the stand's wheel family
(W, σ 4.48): mono-24T → σ 4.3927 (exact). A 16-hollow wheel would want the link +7 %, an
18-hollow −4 %, a 12-hollow is not reachable (needs seat radius 19.5 Å). Scaling a wheel
uniformly (all σ × k) moves its seat chord but the closure for N = 12 needs k ≈ 0.68,
where the classic's crescent supports fall below the validator floor.

Also keep: free link clear of the sprocket tip under it (3.7 Å here), necks clear of the
neighbouring tips (1.0 Å), every link born at r_e (the builder reports `worst_bond`,
`worst_span`).

## 3. Code

- `solve_chain_sigma(R48, Vr, TipR, variant)` — the mono-24T geometry + the closure solve;
  `variant 0` is R2.
- `build_chain_r2(G, type, XL, XR, CY, n_holl, n_run)` — the loop around two EQUAL
  sprockets on a horizontal axis: arcs of `n_holl/2 + 1` teeth (tangent teeth included),
  `n_run − 1` teeth on each run, centre distance `n_run · 3 L`. Rotate the wheels by half a
  hollow pitch so a hollow sits at 90° (`rotate(..., π/24)` for mono-24T), hub θ0 = π/48 +
  π/24. Unequal sprockets: not implemented (see §5).
- `gears chain [omega] [steps] [hold] [gain] [n_run] [brake] [variant]` — the experiment
  (ramp, telemetry, brake ladder, SVG snapshots).
- `gears exportchain [dir] [n_run]` — the editor export (§4).

## 4. In the editor (ParticleCraft)

Catalog (`Assets/StreamingAssets/substances.json`): atom `K23` σ 4.3939 (= 4.3927 ·
r_e(S23)/r_e(W); mass 12, bond as S23), molecule `Chain23`. The sprockets are the shipped
`mono24_23` wheels (Piston23, hub `Rotor13_23`).

- `blueprints/chain_drive23.json` — two sprockets at (25.0, 75.0) and (143.4, 75.0) +
  the 40-tooth chain (240 molecules, 400 bonds), hubs anchored X|Y. Loads, passes the
  launch gate (tests `GearParts23Tests.ChainDrive23_PassesTheLaunchGate`).
- `parts/gears/chain24x24_23.json` — the chain loop alone (no mech). It fits the mono24_23
  pair at centre distance 118.4 Å with the hollows at 90°; for another distance run
  `gears exportchain <dir> <n_run>` (distance = n_run · 14.79 Å) and copy the part.

To drive it: a velocity drive on one hub's θ (the stand ramps to ω 0.15 at gain 4·10⁶,
the hub carries chain + second wheel and settles near 0.07–0.12). The driven sprocket
self-aligns; at birth both are in register.

## 5. Open items

- Unequal sprockets (a gear ratio) need either a sprocket designed for the chain
  (18 hollows on a 36-ring, one substance, −4 % link on its wrap) or a roller-type chain
  (hinge AT the tooth) whose pitch is then matched by scaling the sprockets (k = 0.886 for
  the classic 12T); a rigid roller-chain link that clears the sprocket tips at pitch
  12.5 Å was not found yet (the node over the tip collides at σ 3.7).
- Load limit: the brake ladder ended at the hub ceiling (6.4·10⁶, τ 1.19 ε_B, ratio 0.86),
  not at the chain. Slip grows with load (a few % → 14 %).
- The chain is one substance with the sprocket family's bond strength (ε_B 500 k on the
  stand, 128 k as S23-like in the editor); nothing tore in any run.
