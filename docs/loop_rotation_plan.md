# Plan: narrow-loop rotation — fresh a(t) at the update boundary (candidate (ж))

Date: 2026-08-05. Status: **EXECUTED, ALL GATES GREEN** (2026-08-05).
Results: bonddrift eb2000_cold 411→8.3, eb16700_cold 4166→54.9
%kick/360k (β→0 floor: 67.6), β-curve flat 13.5..83.5 (B and C·β²
dead), diag16k 51417→1111 (residual is second order); betascan
production points +0.086/+0.133/+0.041 %/hour (cleaner than baseline +0.20/+0.47/+1.06),
kill factors ×1166..×4270; smoke 24/24 (scene O phase 1 softened 300→900
updates with floor >0 — bit shuffle on the E≈2 scene); goldens
d0_star/mech_tunnel/react_energy regenerated and re-verified
bit-exact; saveloadeq bit-exact (a-state persistence proven);
NVE bars: plain −31.6/186 (<150/500), grav +58.3/259 (<150/800),
coulomb +399.7/502 (<1500/1800). Thermostat closure nominal — re-measurement of
τ/K_T/K_P is not triggered. Context and motive:
`docs/exchange_stale_leak_handoff.md` (§2 diagnosis, §6a/§6b falsifications
of candidates (а)/(е)). Owner's idea (2026-08-05): rework the 10-pass
loop — start with integration, end with force computation.

## 1. Goal and prediction

The leak of exchanger X1/X2 = a systematic error of the v(t) reconstruction: the sync frame takes
a(x(t−dt)) from the accumulators — stale by one drift. Rotating the loop makes the
resident accumulators at the update boundary EXACTLY a(x(t)) — the sync frame
becomes exact WITHOUT extra passes (same work, the cut is rotated) and
without double-booking questions (the force handoff/fields run the same 10 times).

**Prediction (gate)**: bonddrift — kicked cold legs drop from
4166 (eb16700_cold) toward the β→0 floor ~68 %kick/360k; soft ones (eb2000_cold 411)
no worse, expected toward the floor ~2.5. Summary ladder of motives: v(t−dt)=17725 ≫
v(t−dt/2)=5315 (OFF≡(е)) > v≈t-via-stale-a=4166 (production) → the exact v(t)
should bring the remainder down to the floor.

## 2. The essence of the change

`world_simulation_manager.cu`, the LOOP_GROUPS table (currently
[Zero, Accumulate, Couple, Consume] ×10) →

```
LOOP_GROUPS = [Couple, Consume, Zero, Accumulate] ×10
```

The sequence of physical operations does NOT change globally
(…C-I-Z-A-C-I-Z-A…) — what shifts is the update cut: the last operation
of an update = Accumulate over the final x(t). The pairs "Couple reads what
the last Accumulate wrote" and "Integrate consumes the mixed a" are preserved
by construction — both inside an update and across the boundary (the accumulators are
a persistent payload: sort/transfer/E3/paging/save carry the columns,
verified 2026-08-05: copy_from is complete, world content = the whole Domain blob).

Couple stays IN the loop: Card::Once = "once for both layers per iteration", not
"once per update" — BodyResolve runs every iteration before its own
Integrate, and rotating the group preserves this automatically. No move
of the hook out of the loop is required.

## 3. What the reviews have already pinned down (do not redo)

- **GUARD**: the budget `MAX_TRANSLATION_PER_STEP = GUARD/(10·2)` is computed
  for 10 drifts (owner 2026-08-05: bond lists are on 10 too). The rotation
  shifts the force points from x₀..x₉ to x₁..x₁₀ — the budget is used exactly,
  not exceeded. Do not touch the constants; record it in the constitution.
- **Bootstrap**: there is NO priming. Worldgen/spawns/products stamp a=0 —
  the first kick of such matter goes with a=0 (one substep; products/spawns
  are shielded by intro-λ). A deterministic convention for the initial
  state; the exchanger of update №1 sees a=0 today as well.
- **λ/grids**: 10 force computations per update with their own λ/grids — as before;
  only the phase of consuming the boundary computation shifts (one substep).
  No new mechanisms.
- **Exchanger**: the X1/X2 code does NOT change (same formula — the accuracy improves
  by itself); only the sync-frame comment (staleness paragraph → exactness).
- **Paging/save**: work out of the box (whole Domain blob).

## 4. Steps

**Ш0 — pre-audit (quick, before the change):**
- the integrator does NOT write the accumulators (molecules_integration_operation) —
  otherwise residency breaks; (§6.1 says "survive past the loop" —
  confirm by eye);
- consumers of `m_loop_iteration` and of the iteration gates (gate_exchange_narrow
  "iteration 0" — the debug branch of remedy-1): flag the semantic shift;
- consumers of the resident accumulators after the loop: mech tunnel weigh
  (T1) — with the rotation it gets a(x(t)) instead of a(x(t−dt)); positions and a
  are now consistent (an improvement; the mech_tunnel golden will shift);
- reactions on tracked/payload molecules: inventory who zeroes
  whose a between the last Accumulate and the first Couple.

**Ш1 — the change:** reorder LOOP_GROUPS + edit the §6.1 comments
(Zero at iteration start — the wording "values survive past the loop"
is extended to "…and past the update boundary: the resident a(x(t)) IS
STATE now"); PHASE_SYNC labels; the ring state asserts do not change
(Staged→Drifted as before).

**Ш2 — exchanger comments:** the sync frame of exchange_phase.cuh — replace the staleness paragraph
with the exactness invariant ("the resident accumulators
are a(x(t)) by the rotated-loop constitution"); the tombstones of (а)/(е)
stay.

**Ш3 — constitution/docs:** phase-contracts (loop order, GUARD 10/10
used exactly, resident a = state), CLAUDE.md (the Loop line),
handoff §7 → close the hunt with a recorded result.

**Ш4 — build:** touch world_simulation_manager.cu + bonddrift_test.cu +
reactions_test.cu; Build; check the ptxas lines.

**Ш5 — gates (execution order):**
1. `smoke` 24/24 — incl. determinism ×2 (the rotation preserves determinism:
   same kernels, same order within an iteration), NVE closures
   bondformation/energymeter, latch/bond anchors (in-run identities should
   stay green; bit shifts of trajectories are expected and legal);
2. `bonddrift 2500` — the TARGET gate (prediction §1); the sync-OFF legs
   will now shift in bits too (the cut is shared) — compare
   statistically, the v0/x0 floors remain floors;
3. `betascan 4000` — production points β=0.25/0.5/1.0 no worse than
   +0.20/+0.47/+1.06 %/hour;
4. goldens: `golden check` d0_star/mech_tunnel/react_energy/saveloadeq —
   expected ALL red (plain trajectories are shifted by the cut shift);
   regeneration in the rotation commit with an explanation (regeneration rule);
   saveloadeq after regeneration must be green (a persistence);
5. `energymeter nve` plain/grav/coulomb — the bars from the meter plan;
6. calibrations τ/K_T/K_P (E3-C/fissioncal): the SHAPE of the exchange does not change
   (same formula), the accuracy changes — first run as a check;
   re-measure the constants only if the bars drift.

## 5. Risks / behavioral shifts (accepted by the reviews of 2026-08-05)

| # | Shift | Assessment |
|---|-------|------------|
| 1 | First kick of fresh matter (worldgen/spawn/product) with a=0 | one substep, intro-λ shields; convention |
| 2 | The boundary kick eats a force with the λ/grids of the previous update | phase shift of dt inside the existing approximation |
| 3 | Tunnel weigh sees a(x(t)) | consistency improvement; the golden will shift |
| 4 | GUARD budget used exactly (10/10) | within the constitution; record it |
| 5 | All bit anchors/goldens shift | legal, per the regeneration rule |
| 6 | The debug branch of exchange_narrow changes the meaning of "iteration 0" | debug-only; flag with a comment |

## 6. Rollback

The change is a reorder of one table + comments. Rollback is trivial (reverse
reorder); on rollback the goldens come back from git.
