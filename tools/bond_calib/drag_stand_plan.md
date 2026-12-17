# Drag-exchange stand plan (prove-before-machinery, 2026-07-13)

Context: the engine's X1/X2 impulse exchange has an inherent residual heating
A·β + B·β² (A≈0.166/h, B≈0.026/h engine units; +8.7%/h at β=0.5) that survived
both the sync frame and the narrow placement (refuted 78c77dc). The only
remaining direction: DRAG formulation — the exchange writes an acceleration
contribution (drag toward equipartition) instead of velocity impulses. The
blocker question: can its BOOKKEEPING close the ledger? Test on the toy first.

## Toy facts (tools/bond_calib/bond_calib.py, all committed)
- class Sim: pos/vel/ebuf (float64), PBC box L, P.dt=0.004, P.sub=10 substeps
  per update; m=1 all; μ_pair=0.5.
- step(): forces Fs → +½dt·Fs (sync frame) → exchange() → extract → latch_s →
  formation(K) → rupture → −½dt·Fs → 10× [F=forces(); vel+=F·dt; pos+=vel·dt].
- exchange(): mutual-nearest contact pairs (r<RCONTACT=1.62), radial KE
  K=0.25·vrad² relaxed toward pool/(1+4c) (TOY convention E_buf=c·T!), β-step,
  sign rule (absorb only approaching vrad<0, release only separating), clamps
  dE≤0.999K and dE≥−2·0.999·min(ebuf), velocity update ±dvr/2 along axis,
  buffers += dE/2 each. Momentum-conserving. Transactions exact to 1e-15
  (stand_micro).
- Reference toy numbers: hot gas (hex a=1.7 ρ≈0.4, N=210, v0=5 uniform dirs,
  buffers seeded at eq E=c·T, T=0.5v0², c=P.c=5): impulse scheme (sync built
  in) slope ≈ +3.5e-5 rel(KE0)/upd at β=0.5 (dispcap stand). Pure NVE ≈ 0.
- save_data(tag, **arrays) → out/*.npz. Stands registered in ALL dict + CLI.

## Drag formulation (toy)
- Pairing FIXED per update (mutual-nearest contacts at update head — mirrors
  engine K1 notes); geometry (axis, v_n) FRESH each substep.
- Per substep, per pair: relax with β_sub = β/P.sub: K=0.25·v_n²,
  pool=K+ebuf_i+ebuf_j, K_tgt=pool/(1+4c), dK=β_sub(K_tgt−K); sign rule and
  clamps as in exchange() (eps cap: none in toy beyond 0.999K / buffer lo).
  Desired dv_n from KE (same formula as impulse: v_n_new=sign·2√(K−dK)).
  APPLIED AS FORCE: a_rel = dv_n/dt along n̂; per molecule a_i = ∓(dv_n/2)/dt·n̂
  (equal masses). Added to the substep's F BEFORE the kick (vel += (F+A_drag)·dt).
- Bookkeeping variants (the experiment):
  (i) drag_est: dE_pair = −dK computed at decide time (pre-kick v_n) — the
      cheap estimate; buffers += (−dE... i.e. +dK absorbed)/2 each. Sign: when
      drag absorbs (dK>0 → K decreases): wait — keep the impulse convention:
      buffers get +dE/2 with dE = the intended buffer delta = +dK_absorbed
      (= −ΔK_intended). Mirror exchange() signs exactly with β_sub.
  (ii) drag_trap: EXACT per-kick attribution. ΔKE decomposes additively per
      force: W_i = a_i·dt·(v_old_i+v_new_i)/2 (dot, m=1). Pair drag work
      W = Σ_{i∈pair} W_i. Buffers += −W/2 each (post-kick pass; needs v_old
      copy). Micro-test must show E_total conserved to ~1e-15 per substep.
- Buffers clamp at 0: if −W/2 would underdraw a buffer, clamp and record
  ledger_slip (report; should be ~0 at equilibrium).

## Stand: stand_dragexchange(n_upd≈2500)
Scene = dispcap hot gas above (one seed 11). Schemes × β grid:
  {impulse(reference), drag_est, drag_trap} × β{0.25, 0.5, 1.0} = 9 runs.
Measure per run: slope of (etotal−E0)/KE0 per upd (LSQ), end drift, osc RMS.
Plus per scheme at β=0.5: relaxation k (hot-seed buffers ×50 (T→50·eq?) reuse
driftlaw/eledger-C style: seed ebuf ×50, fit log-linear k over early decay)
AND stationary share E/(T+E) at run end — physics equivalence vs impulse.
Plus micro: one-pair single-substep trap exactness printout.
save_data all traces. Print full table (feedback: full table + plot).

## Gates / outcomes (agreed bar)
- drag_trap slope ≪ impulse slope (×10+) at all β → direction ALIVE → engine
  prototype rung next (flag + betascan point).
- comparable (×<3) → a wash → keep impulse (its error is measured heat,
  eaten by thermostat; ledger drift poisons thermometer/gates — stricter bar).
- worse → closed by data.
- drag_est expected worse than trap; its gap = value of exact attribution.
- Physics equivalence: k and share within ~20% of impulse — else not a
  drop-in replacement (report, judge).

## Engine-transfer caveats (write into conclusions regardless)
- Engine velocity caps break trap attribution (clamp edits v_new outside the
  per-force decomposition) — engine variant must handle (e.g. attribute
  pre-clamp, charge clamp loss separately).
- Buffer deltas become 10×-frequent → integer quantization truncation
  accumulates differently; seam bit-identity of the pair W must be re-proven
  (v_old+v_new of BOTH molecules enters — new negation template needed).
- Toy float64; engine float32.

## After the run
Commit stand + results in message; update handoff
(docs/exchange_sync_frame_handoff.md) with the verdict; memory:
project_speed_scale_law (drag stand results).
