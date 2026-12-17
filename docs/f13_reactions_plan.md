# F13 — Reactions A+B ⇄ C: Design & Implementation Plan

Status: PLAN (owner decisions agreed 2026-07-04, Group-3 planning session).
Covers F13 of `scenarios_group3_engine_requirements.md`; supersedes the
requirement text where marked. Depends on `f10_substances_api_plan.md`
(validator service, schema v2, SetSubstances contract). Independent of the
field module (charged product types compose automatically via the type swap).

---

## 1. Goal

Combustion fronts, chain-reaction explosives, visible assembly/dissociation at
atom zoom. The only Group-3 feature that changes world topology at runtime:
fusion A+B→C(+D), fission C→A+B, declared as data per scenario.

## 2. Owner decisions (fixed)

| # | Decision |
|---|----------|
| R1 | Reactions are a **separate JSON document** mirroring the substances contract: one document, client owns composition, set pre-init, fixed for the instance lifetime, persisted with saves, absent/empty = feature fully dormant. |
| R2 | Rule shapes v1: fusion `A+B → [C]` **or** `[C, D]` (two-product fusion ships in v1, owner), fission `C → [A, B]`. One unified event executor ("place K products"). A=B (dimerization) allowed. |
| R3 | **Fusion trigger v1 = molecule-COM proximity** (simplification, owner-approved): centers within `reactionRadius` + relative KE ≥ `activationEnergy` + probability draw. The honest alternative (atom-site proximity, orientation-dependent chemistry) is a **recorded upgrade path**: catalog rules gain optional reactive-site binding, only the propose-phase candidate filter changes — pairing protocol, commit, and event mechanics are untouched. |
| R4 | **No mass/atom balance validation whatsoever** (owner: "it's a game — trust the operator"). Requirements F13-R4 is removed. Momentum math uses the actual declared masses, whatever they are. |
| R5 | Fission triggers — **both**: (a) impact — any neighbor within the contact radius with ½μ·v_rel² ≥ `dissociationEnergy` (μ = reduced mass; the threshold itself filters weak crystal-neighbor contacts — no impactor-type restriction); (b) stochastic — `ratePerStep` probability per update (thermal-decay proxy). Contact radius = single **constexpr** for the whole simulation (`REACTION_CONTACT_RADIUS`), not per-rule. |
| R6 | **Impactor pays nothing** ("terminator effect" accepted, owner): `dissociationEnergy` is a trigger threshold only; the impactor's velocity is never touched (locality of event mutations preserved). Consequence: fission `deltaE` must be **≥ 0** in v1 (validator enforces; endothermic breaking is expressed qualitatively by the threshold). |
| R7 | **ΔE injection = immediate kick to the product itself** (neighbor-kick design rejected by owner). Single product: velocity kick √(2·ΔE/m) in a deterministic-hash direction, capped by the velocity limit — the reactant momentum transfer is exact, the ΔE part is momentum-neutral **statistically** (zero-mean over events; requirements F13-R7 reformulated accordingly). Two products (C+D fusion, fission): kick ± along the placement axis — momentum-exact, no hash needed. λ soft-intro (R9) is what makes the immediate kick safe. |
| R8 | Reactions execute **between two molecule preparations**: `molecules prep → REACTIONS → molecules prep #2 → LJ prep → …`. The phase sees a strictly canonical world (fresh transfer + chunk sort + windows); prep #2 re-canonicalizes the mutated set. Empty catalog → BOTH the phase and prep #2 are skipped → today's pipeline bit-exactly (F13-R14 by construction). |
| R9 | **λ-lifecycle is a shared prerequisite** (serves reactions, editor spawn, future source bands): per-molecule `lambda` exists and is plumbed into the fused kernel already; enable the `min(λᵢ, λⱼ)` pair combination (currently hardcoded 1.0f), add the per-update tick, set intro-λ on content-edit spawn and on reaction products. |
| R10 | **Refractoriness**: a molecule with λ < 1 neither proposes nor accepts reactions (no cascades inside the ramp; ramp length becomes the chain-reaction pacing knob). |

### 2.1 Event conventions (owner-ratified 2026-07-04)

- **P1 Angular momentum (fusion).** Pair angular momentum about the event COM
  (orbital + both spins) maps to `ω_C = L / I_C`, clamped by
  `ANGULAR_VELOCITY_LIMIT`; if C has rotation disabled (MoI = 0), L is dropped
  silently. (This is the "to the extent MoI allows" of requirements F13-R5.)
- **P2 Fission placement.** Products placed inside C's footprint **along C's
  orientation axis** (deterministic); velocities `v_C + ω_C × r_offset ± Δv_sep`
  — momentum exact, parent spin carried as orbital motion to first order;
  products additionally inherit `ω_C` where their MoI allows.
- **P3 Capacity failure = whole-event cancel.** Product slots are reserved
  atomically (atomicAdd + rollback, the spawn-machinery pattern) BEFORE any
  mutation; if reservation fails, the event is cancelled entirely — reactants
  survive — with a visible log signal (code-77 convention; F13-R12). Never a
  half-event.

## 3. Reactions catalog & API

### 3.1 Schema (`reactions.json`, referenced by substance NAMES)

```jsonc
{
  "version": 1,
  "reactions": [
    {
      "name": "combustion",                                  // logs/UI only
      "fusion": { "a": "Fuel", "b": "Oxidizer", "products": ["Exhaust"] },
      "reactionRadius": 6.0,        // Å; validated ≤ chunk (12.5) — chunk scan must see every pair
      "activationEnergy": 12.0,     // rel-KE threshold; 0 = barrierless
      "probability": 0.5,           // per contact-step; 1 = deterministic
      "deltaE": 30.0                // >0 exo (kick, R7); <0 endo — gate becomes rel KE ≥ max(Ea, −ΔE)
    },
    {
      "name": "decay",
      "fission": { "c": "Exhaust", "products": ["Ash", "Gas"] },
      "dissociationEnergy": 50.0,   // impact channel (R5a)
      "ratePerStep": 1e-6,          // stochastic channel (R5b); 0/absent = off
      "deltaE": 10.0                // v1: ≥ 0 (R6)
    }
  ]
}
```

Physics note (honest ledger, F13-R7): fusion is an inelastic merge — the
COM-frame relative KE (½μv_rel²) is inherently absorbed by momentum
conservation. Endothermic rules ride exactly this sink (proceed gate
`rel KE ≥ max(Ea, −ΔE)`); exothermic ΔE is re-injected via the R7 kick. The
only undeclared energy flow is the λ-ramp's residual work — measured on the
acceptance scenes as |E_actual − Σ ΔE_declared|.

### 3.2 API (mirrors the substances contract)

```c
API_EXPORT int SimAPI_SetReactions(const char* json);   // pre-init, after SetSubstances;
                                                        // atomic accept/reject; absent = empty catalog
API_EXPORT int SimAPI_ValidateReactions(const char* substancesJson,
                                        const char* reactionsJson,
                                        char* buf, int bufSize);
    // stateless dry-run (needs the substance names for context — both docs are
    // inputs, purity preserved); same two-call buffer + JSON report format as
    // SimAPI_ValidateSubstances (violations only; no derived section in v1)
API_EXPORT int SimAPI_GetReactionsJson(char* buf, int bufSize);  // mirror of GetSubstancesJson
```

Save writes `reactions.json` next to `substances.json` (same cache→save-folder
copy path); `SimAPI_Load` picks it up when present (F13-R13; molecule current
type already persists).

### 3.3 Validation (rides the F10 validator service)

| Code | Check |
|------|-------|
| `MALFORMED_JSON` / `UNSUPPORTED_VERSION` / `MISSING_FIELD` / `WRONG_TYPE` | structural (shared with F10) |
| `UNKNOWN_SUBSTANCE` | a/b/c/products name not in the substances document |
| `REACTION_RADIUS_RANGE` | not in (0, chunk width 12.5] |
| `PROBABILITY_RANGE` | not in (0, 1]; `RATE_RANGE`: not in [0, 1] |
| `ACTIVATION_NEGATIVE` | Ea < 0; `DISSOCIATION_NONPOSITIVE`: E_diss ≤ 0 |
| `FISSION_DELTAE_NEGATIVE` | fission ΔE < 0 (R6) |
| `PRODUCTS_COUNT` | fusion: 1–2; fission: exactly 2 |
| `DUPLICATE_RULE` | second fusion rule for the same unordered type pair {A,B}, or second fission rule for the same C |

NaN/Inf-safe predicates as in F10 §6.2. No balance checks (R4).

## 4. GPU rule data

Host-compiled at init from the catalog (with `molecules::TYPES_LIMIT = 64`
after F10 step 0):

- fusion matrix `[64 × 64] → rule_idx` (uint8, 4 KB, global memory — the
  reaction phase is not a hot path), symmetric fill for {A,B};
- fission vector `[64] → rule_idx`;
- rules parameter array (radius², Ea, P, ΔE, E_diss, rate, product type ids,
  product count);
- per-type `participates` bitmask — molecules of non-participating types are
  skipped before any neighbor work (this is what keeps inert scenes ~free and
  the burning-front budget comfortable).

## 5. λ-lifecycle prerequisite (standalone work block, lands first)

Verified current state: `molecules.lambda[]` (`lambda_t`, exponential index)
exists and is staged per-site into `LjTypeLambda` (`4_build_lj_type_lambda_
operation.cuh`) and loaded by the fused kernel; the pair combination in
`lj_force_math.cuh` is commented out (`lambda = 1.0f` hardcoded, line ~36).

Work items:
1. Audit/force **mature λ** as the default everywhere molecules are created
   today (worldgen fillers, load path) — enabling the combination must be a
   no-op for existing content: `min(1,1)·F = F` exactly, bit-identical.
2. Enable the `min(λᵢ, λⱼ)` combination in the force math (data is already
   loaded — delta is one min + one mul). Gates: ncu Duration on the fused
   kernel (standing rule), self-variance bit-exact on the standard scene.
3. **Tick kernel**: increment non-mature λ indices once per update (cleaning-
   adjacent slot in molecules prep). Ramp length = constexpr with runtime
   override candidate later (it is the chain-pacing knob, R10).
4. Intro-λ at creation: `DomainContentEditor::spawnMolecules` (editor "Spawn
   50k" gets overlap softening for free — F10 scenario benefit) and the
   reaction event executor (products). Worldgen/load stay mature.

## 6. Reaction phase

### 6.1 Pipeline placement (R8)

```
update():
  molecules::PreparationPhase        // canonical world, fresh chunks & windows
  reactions::ReactionPhase           // NEW (skipped when catalog empty)
  molecules::PreparationPhase #2     // re-canonicalize the mutated set (skipped too)
  lj::PreparationPhase → verlet → narrow loop → trailing prep (unchanged)
```

The extra prep is paid only in reaction scenes (owner-accepted; prep is fast).
Topology is stable across the whole narrow loop (F13-R10 by construction).

### 6.2 Pairing protocol — mutual proposal, no atomics (F13-R8/R9)

1. **Propose**: every mature (λ=1, R10) molecule of a participating type scans
   its chunk + 8 neighbors (positions are fresh); candidates filtered by rule
   matrix, distance ≤ radius, rel KE ≥ gate, per-pair probability draw; the
   proposal is the **deterministic argmin** by distance (tie-break by stable
   pair key). Frozen-skin molecules never participate (F13-R11, same predicate
   as content edits).
2. **Commit**: a pair reacts ⟺ proposals are mutual (i→j AND j→i). Pure
   function of positions/velocities — no atomics, no warp-order dependence.

Structural guarantees: ≤ 1 reaction per molecule per update (each proposes one
partner); "A between two Bs" yields exactly one event; double-consume is
impossible. Fission triggers evaluate in the same scan (impact: max rel-KE
neighbor within `REACTION_CONTACT_RADIUS`; rate: one hash draw); a molecule
with both a mutual fusion commit and a fission trigger resolves fusion-first
(deterministic rule, documented).

Probability/direction draws: `hash(world_seed, update_index, stable molecule
identity)` where identity = (source domain grid position, source molecule
index) — reproducible because the simulation itself is bit-deterministic, and
shared across domains via window refs (see 6.3).

### 6.3 Domain seams — symmetric redundant decision (F13-R11)

A straddling pair (A in D1, B in D2) is decided **independently and
identically** by every domain that can be affected: each domain evaluates
proposals for all molecules within its own area + a `reactionRadius` halo
margin (windows provide neighbor molecules; their velocities are readable
through the window refs `(source domain, mol idx)` — verified, no new
plumbing). Same inputs + same pure function + shared hash identities → same
decisions everywhere, no communication. Mutation ownership:

- each domain mutates only molecules it owns (consume/replace);
- the product(s) are created by the domain containing the pair COM (which
  always sees both reactants: separation ≤ 12.5 Å < 20-unit halo — including
  the rare corner case where the COM lands in a third domain).

Redundant-compute overhead: (75+2·12.5)²/75² ≈ 1.8× of a non-halo scan, once
per update, participating types only — accepted.

### 6.4 Event executor (unified "place K products", R2/R7/P1–P3)

Per-domain event list (from commit) is applied in stable sorted order
(determinism of slot assignment and compaction):

1. Reserve capacity for net new molecules (P3; fail → cancel event + log
   signal `REACTION_DROP_CAPACITY`, code-77 convention).
2. Fusion: product C written over the owned reactant slot (or appended if the
   COM-domain owns neither); partner marked dead. `v_C = (m_A v_A + m_B v_B)/m_C`
   (exact); ω per P1; λ = intro (R9/R10).
3. Fission: A over C's slot, B appended; placement/velocities per P2.
4. ΔE kick per R7 (single product: hash direction, √(2ΔE/m), velocity-capped;
   two products: ± along the placement axis).
5. Dead-mark compaction (remove-machinery pattern, deterministic order), then
   prep #2 re-sorts and rebuilds windows.

## 7. Implementation steps (commit order)

0. **λ-lifecycle** (§5) — standalone block with its own gates.
1. **Catalog**: schema, parser, validator (+ negative matrix in SimTests),
   `SetReactions`/`ValidateReactions`/`GetReactionsJson`, save/load
   persistence, GPU rule tables. New files under `Sim/core/substances/` (shared
   validator home) + `Sim/physics/reactions/` (vcxproj + filters).
2. **Phase skeleton**: pipeline gating (dormancy short-circuit, prep #2
   toggle), per-domain event buffers, empty-catalog bit-exactness gate.
3. **Fusion**: propose + commit + executor (single product first), seam scan,
   refractoriness. Directed unit scenes: single pair fuses exactly once with
   exact momentum (numeric assert); conflict scene (A between two Bs) → one
   event; straddling pair at a domain seam → exactly one event, both-domain
   bookkeeping consistent.
4. **Fission**: both triggers, two-product executor (P2), capacity cancel
   (P3) demo. Unit scene: single C splits on impact; rate channel half-life
   statistical check.
5. **Two-product fusion** (C+D) — reuses the fission placement path; catalysis
   smoke (`A+B→[A,D]`).
6. **ΔE & scenes**: kick injection, combustion-front scene (self-sustaining
   front through premixed fuel/oxidizer; front speed monotone in Ea and P —
   3-point sweep), explosive-crystal chain reaction (no code-77 in tuned
   params; deliberate overload demonstrates the drop signal).
7. **Verification closure**: determinism (two seeded runs bit-identical —
   self-variance methodology extended to a reaction scene), F13-R14 dormancy
   bit-exact + zero-overhead, F13-R15 front scene ≥ 70% of baseline
   integration rate, full smoke set + sanitizer on the crystal scene.

## 8. Non-goals / recorded upgrade paths

- Reactive-site (atom-proximity) triggers — R3 upgrade path, schema extension,
  propose-filter change only.
- Impactor energy payment (removing the terminator effect) — would re-open
  event locality; revisit only if a scenario visibly suffers.
- >2 reactants/products, catalysis beyond the natural `A+B→[A,D]` form,
  intra-molecular chemistry, charge transfer / F12 coupling (revisit after
  both ship).
- ΔE ledger instrumentation beyond the acceptance measurement (φ-pass etc.) —
  see field module §8.
