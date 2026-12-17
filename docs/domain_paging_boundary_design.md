# Boundary Problem of Rigid Molecules Under Domain Paging

**A design rationale: from problem statement to solution.**

This document records *how* the solution was reached, not only what it is. At each
decision point it lists the alternatives that were weighed, why the rejected branches
were rejected, and what was chosen. The final solution is described in **general
(architecture-level) form**; implementation specifics are deliberately omitted.

---

## 1. Problem statement

### 1.1 Context — the constraints that make this hard

- **Atoms are ephemeral.** Persistent storage holds *molecules* (center of mass +
  orientation). Atomic LJ sites are expanded from molecule state only during the
  integration phase and are never stored.
- **Rigid multi-atom molecules.** A molecule is a rigid body of LJ sites whose sites may
  extend up to `R_mol = 12.5 Å` from the center. Sites cannot be relaxed individually —
  the whole rigid body must translate/rotate as a unit.
- **Multi-domain world with paging.** The world is tiled into 75×75 domains that load /
  unload as the camera moves, giving an effectively unbounded explorable world.
- **Persist-on-page-out.** A domain leaving the working set is *saved in its evolved
  state*, not discarded.
- **Stiff potential.** LJ repulsion ~ `r⁻¹²`. Energy and force are violently sensitive to
  inter-site spacing.

### 1.2 The two failure modes

**(A) Page-in overlap.** When a domain loads, a molecule whose center sits within
`R_mol` of the shared boundary expands into atoms, some of which fall geometrically
*inside the already-resident domain*. They materialize on top of live atoms → deep
overlap. Because the bodies are rigid, deep overlap produces enormous forces/torques →
explosion. A force limiter contains the worst of it but it is a standing source of
instability.

**(B) Page-out hole.** A molecule owned by a neighbor domain contributed atoms into one
of our boundary chunks. When the neighbor unloads, those atoms vanish → a hole / force
discontinuity at the seam.

Both are the same structural fact: **matter is created/destroyed, one whole molecule at a
time, at a seam between two pieces of independently-evolved matter.**

### 1.3 Root cause

The seam between two uncorrelated configurations of a stiff short-range potential cannot
be made stable by construction:

- sites that land **too close** → repulsive core → explosion (needs a *bounded force*);
- sites that land **too far** → fall down the attractive well → excess PE→KE → heating
  (needs a *thermostat*).

This is the universal MD initial-condition problem — no hand-built configuration of a
stiff potential is stable without controlled relaxation — specialized here to a
**moving** seam between **rigid** bodies whose atoms are **ephemeral**.

> **Diagnostic insight.** A 12.5 Å-deep overlap is a *symptom that the stored seam was
> never equilibrated*. If the stored world were globally equilibrated, paging would
> introduce only thermal-scale (sub-σ) mismatch, which is trivially healable. Deep
> overlap means independently-filled domains met without reconciliation — e.g. the load
> history `A,B → A → A,B`, where `A` keeps evolving while `B` is absent, so the `A|B`
> seam diverges.

### 1.4 Scope — the concrete pain vs. the ambitious framing

The *tangible, present* pain is narrow and worth stating plainly:

> **Moving the camera through the world makes molecules acquire spurious velocity from
> seam overlaps.** That is the bug that hurts.

Everything else here — energy accounting, absorbing boundaries, the fidelity of the
off-screen physics — is secondary, and only some of it is needed for some simulations. The
minimal cure for the actual pain is the **closed-world simple freeze** (§3.A); the full
stack (§3.B) is the heavier answer for more ambitious framings (endless open worlds,
energy-faithful boundaries). Read §3.A first; reach for §3.B only when a scenario genuinely
demands it.

---

## 2. Decision space

Each subsection is one fork in the road: the question, the options, the rejected
branches, and the choice.

### 2.0 The decisive fork: open world or closed world? (ask this first)

This single question selects almost everything below.

| World | Energy | Right boundary | Machinery |
|---|---|---|---|
| **Closed / bounded** (container, asteroid interior) | Conserved — no sink to build | A real reflecting wall; a static frozen skin at any LOD seam | **Minimal** — see §3.A |
| **Open / endless** (fly-through, "world without end") | Must leave the frame | An absorbing, energy-accounted boundary | **Full stack** — see §3.B |

The concrete present pain (movement-induced overlap velocity, §1.4) lives in the **closed**
row and is solved by §3.A. The elaborate forks below (§2.4–2.7: energy loss, accounting,
thermostats) only arise once you commit to the **open** row — do not pay for them in a
closed world.

### 2.1 How are walls / static boundaries represented? (framing constraint)

| Option | Pros | Cons |
|---|---|---|
| **A. Frozen molecules** (matter pinned in place) | Reuses the existing Verlet / force machinery; no new code path; consistent with the "world of particles" concept | Costs N particles; needs a "pinned" flag; surface has LJ corrugation |
| B. Analytic / SDF walls (circle, rect, line) | Smooth, cheap per-wall, trivially editable | Requires a *second* neighbor-search contour (which primitive acts on which particle) — effectively a parallel physics path |

**Chosen: A.** B's hidden cost is a whole second "neighbor list" for primitive→particle
interaction — a parallel physics engine. Frozen molecules ride the existing pipeline.
This choice matters downstream: the eventual **frozen edge** of the moving boundary is
just pinned molecules — the same mechanism.

### 2.2 What primitive heals an overlapped seam?

| Option | Idea | Note |
|---|---|---|
| **A. Overdamped / quench warm-up** | First K steps with strong velocity damping + force cap; overlaps slide apart instead of springing | "Energy minimization for the poor"; reuses the integrator |
| **B. Soft-core + λ ramp** | Newly-introduced interactions start soft (finite at `r→0`) and ramp 0→1 | Alchemical particle insertion; reuses the existing per-pair λ (`BuildLJTypeLambda`) |
| **C. Pre-equilibrated periodic stamps** | Relax a periodic cell once, then *tile* it | Same-substance seams are seam-free by construction |

These are **complementary, not exclusive**: C minimizes mismatch up front, A/B heal what
remains.

> **Critical sub-decision.** (B) requires a *bounded core*. `λ · (hard r⁻¹²)` still
> diverges at deep overlap — λ scaling removes the *discontinuity in time*, the bounded
> core removes the *infinity in magnitude*. They are **orthogonal and both required**.
> The existing force limiter already supplies the bounded core.

### 2.3 Moving frontier: heal the divergence, or prevent it? (central fork)

| Option | Mechanism | Effect |
|---|---|---|
| **A. Soft-introduction "skin"** | λ ramps 0→1 on page-in (1→0 on page-out) over a band; soft-core lets deep rigid overlaps slide; load predictively off-screen | **Heals** an already-diverged seam |
| **B. Time-gradient boundary** | "Time slows" toward the edge — a per-molecule effective-timestep field `s(x) ∈ [0,1]` → 0 at the simulated edge, so edge matter freezes | **Prevents** divergence: a frozen edge never evolves away from the stored neighbor |

Walking the `A,B → A → A,B` history under (B): when `B` unloads, `A`'s right edge
**freezes the moment `B` leaves**. `A` keeps living in its interior, but the seam stays in
exactly the state `B` last saw → on reload it is **consistent by construction**, no deep
overlap.

**Resolution: both, for different jobs.**

- (B) time-gradient → the **off-screen world boundary** of an endless world (prevents
  divergence; cheap; per-molecule `s(x)` field).
- (A) soft-introduction → **visible-region construction seams** (editor `A|B` interfaces)
  and any **procedurally-generated frontier** never baked consistent (heals divergence;
  can run off-screen in the frozen zone with effectively unlimited relaxation budget).

(B) preserves a *good* seam but cannot *create* one from an overlapped bake → (A) is still
needed wherever the seam starts bad.

### 2.4 Does the time-gradient lose energy?

| Regime | Result |
|---|---|
| **Continuous limit** | Scaling *both* the position and velocity updates by the same `s(x)` is a state-dependent **time reparametrization** → trajectory unchanged → **energy conserved**. Freeze/thaw is reversible: a frozen molecule keeps its KE and resumes it on thaw. (Requires pairwise equal-and-opposite forces.) |
| **Discrete dt** | A position-dependent timestep breaks the symplectic / reversible structure of leapfrog → **secular energy drift** (sign not guaranteed). `NEWTON_LAW_ENABLED = false` *amplifies* it: when `s_i ≠ s_j`, any asymmetry in the per-particle forces no longer cancels. |

> **Reframing theorem.** An **absorbing** (non-reflecting) boundary is necessarily
> **non-energy-conserving** — outgoing energy must *leave*. A perfectly conservative
> boundary must **reflect** → the window becomes a sealed box. For a *window onto a larger
> world*, energy leaving the frame is **physically correct**: it is energy radiating into
> the un-rendered bulk. So the goal is not conservation, it is **accounting**.

### 2.5 Energy policy: lose it, or account for it?

Requirement: do not silently lose energy — *account* for it.

| Option | Idea | Verdict |
|---|---|---|
| A. Damped sponge | Accept controlled loss; a thermostat pins bulk T so the frame never cools | Works, but energy is untracked |
| B. Position-dependent mass `H = p²/2m(x) + U` | A *true* Hamiltonian → exact conservation; heavy → slow → freeze | Introduces a fictitious force ∝ `v²·∇m` → spurious density artifact at the edge |
| C. Reversible variable-dt | Symmetric (implicit) step → bounded, non-drifting energy without a thermostat | Closest "honest" variable-time fix; needs a small per-molecule iteration |
| **D. Extended-system / reservoir variable** | Add a DOF to the Hamiltonian; outgoing energy is booked into it; the *extended* H is exactly conserved | **Chosen direction** — energy accounted, not lost |

**Chosen: D**, the Nosé–Hoover philosophy. Remarkably, Nosé's method *originates from a
time-rescaling variable* `s` — the same intuition as the time-gradient — completed with a
conjugate momentum and a ledger term so the extended Hamiltonian is exactly conserved.
The reservoir variable is a one-coordinate stand-in for "the rest of the infinite world":
visible particles exchange energy with it (absorbing boundary, no reflection) while the
books close exactly (a verifiable invariant, no mystery drift).

### 2.6 Which extended-system realization?

| Option | Pros | Cons |
|---|---|---|
| Local **Nosé–Hoover** | Deterministic; exact invariant `H_NH` | Needs a global reduction (`Σ χ m v²`) + broadcast each step (a sync point); weakly dissipative (rings / can reflect); messy invariant when coupling `χ(x)` varies in space |
| **Langevin buffer** (= Brooks–Karplus stochastic boundary) | Fully **local per-molecule** (no reduction/sync); naturally **dissipative** → a good absorber; stateless counter-based RNG (nothing to persist across paging); trivial per-molecule ledger | Stochastic (not a single deterministic trajectory) |

**Chosen: Langevin buffer.** It fits a massively-parallel per-molecule pipeline, and for a
*boundary* the dissipation is the feature. The synthesis: the friction ramp `γ(x)` is
**the energy-accounted realization of the original "time slows toward the edge"
intuition** — same physical calming, but the energy is booked into `E_bath` instead of
silently drifting.

### 2.7 Bookkeeping granularity

A domain is an **open subsystem** — `KE + PE + E_bath` alone is *not* constant per domain.
The complete, paging-consistent invariant adds boundary-flux and introduction-work terms
(§3.3). Stored *with the domain*, it gives: paging consistency (frozen ⇒ zero flux ⇒
preserved), the global invariant as a plain sum, and per-domain drift as a **localized bug
detector**.

---

## 3. The solution (general form)

Two regimes, matched to whether the world is **closed** or **open** (§2.0). Pick by that
single question; do not import open-world machinery into a closed world.

### 3.A Closed-world variant — the minimal default (solves the actual pain)

For a **bounded, closed** world (a sealed container, "inside an asteroid"), the present
pain — movement-induced overlap velocity — is cured *minimally* and *without any* of the
open-world machinery. There is no energy sink to build, because energy has nowhere to leak.

**Decisive sub-fork: can you integrate the whole world every frame?**

- **It fits the per-frame budget** → **do not page.** Simulate the entire closed world; the
  only boundary is the real container wall (pinned "rock" molecules — reflecting, on-brand
  for "a world of particles"). The paging seam, and therefore the overlap pain, *does not
  exist*.
- **Too big to integrate every frame** → page with a **consistent frozen skin**:
  - **working-set interior** — full dynamics;
  - **working-set boundary skin** — pinned (paused, *not* quenched: the save/load already
    persists linear + angular velocity *and* acceleration per molecule), held consistent
    with the frozen storage beyond it;
  - **outside the working set** — frozen storage.

  The live interior only ever interacts with the consistent skin, never with stale storage,
  so **no divergence → no overlap → no spurious velocity.** That is the cure.

**Why it is minimally invasive:** it reuses the pinned-molecule mechanism and the existing
save/load. No thermostat, no λ ramp, no time gradient, no ledger.

**Design constraint:** skin thickness `≥ R_mol + cutoff (≈ 12.5 Å + cut radius)`, so the
live interior's forces never reach past the skin into stale storage.

**Energy is a by-product, not the point.** A static field does no work on the frozen side
(work = force × displacement, and the frozen displacement is zero), so the boundary absorbs
*momentum* but not *energy* — energy is conserved for free. Momentum is not conserved (the
walls take it), which is both physically correct for a container and already true of the
current boundary. For the immediate pain, neither property is even a requirement; they come
along regardless.

### 3.B Open-world variant — the full stack (for endless / energy-faithful worlds)

#### 3.B.1 The layered moving boundary

From the visible interior outward:

1. **Bulk** — pure Hamiltonian MD (`γ = 0`, `λ = 1`); optionally a global thermostat for
   long-run temperature stability.
2. **Langevin buffer band** — friction / temperature profiles `γ(x), T(x)` ramp from 0 in
   the bulk to their maxima at the edge. Absorbs outgoing disturbances (no reflection) and
   thermalizes any mismatch from freshly paged matter.
3. **λ soft-introduction** — co-located in the band: newly paged-in molecules ramp their
   interactions 0→1 (1→0 on page-out) on a bounded core, so deep rigid-body overlaps slide
   apart instead of exploding.
4. **Frozen edge** — the outermost shell is pinned molecules (excluded from integration):
   bit-exact stored state, mates with the stored neighbor, energy-clean as a static field.
5. **Predictive loading** — domains load a band *beyond* the visible edge, so all of the
   above reconciliation happens off-screen.

Prevention layer (upstream): a **globally-equilibrated bake / pre-equilibrated periodic
stamps** so stored seams start consistent and paging only ever introduces thermal-scale
mismatch.

#### 3.B.2 Equations (general form)

Modified equation of motion inside the band (per molecule; same form for angular DOF with
`m → I`, `v → ω`):

```
m dv/dt = F(x) − γ(x)·m·v + sqrt( 2·γ(x)·m·kT(x) )·η(t),   ⟨η(t)η(t')⟩ = δ(t−t')
```

Discrete update — symmetric splitting (BAOAB); the single thermostat point is `O`:

```
B: v ← v + (F/m)(dt/2)
A: x ← x + v(dt/2)
O: v ← c1·v + c2·ξ,   c1 = exp(−γ(x)·dt),   c2 = sqrt( (kT(x)/m)(1 − c1²) ),   ξ ~ N(0,1)
A: x ← x + v(dt/2)
B: v ← v + (F/m)(dt/2)
```

In the bulk `γ = 0 ⇒ c1 = 1, c2 = 0`, so `O` is the identity and the scheme reduces to
ordinary Hamiltonian MD. **One integrator serves both regions**, selected by the `γ(x)`
profile.

#### 3.B.3 Per-domain energy ledger

Five terms, accumulated at well-defined pipeline points, stored as part of domain state:

```
E_domain = KE + PE_internal + E_bath + E_flux + E_lambda  ≈  const
           (per domain, to integrator precision)
```

- `KE` — translational + rotational kinetic energy of owned molecules.
- `PE_internal` — pair energies, with cross-boundary pairs **split half-and-half** between
  the two owning domains, so `Σ_domains PE_internal = total PE` exactly.
- `E_bath` — Langevin ledger: cumulative `½m(v_before² − v_after²)` over the `O` step
  (energy handed to the reservoir).
- `E_flux` — energy carried by molecules **crossing domain boundaries** (booked in the
  transfer pipeline).
- `E_lambda` — introduction work `∫ (∂U/∂λ)·λ̇ dt` from the soft-introduction ramp (the
  Hamiltonian is explicitly time-dependent through `λ(t)`).

**Properties:** paging-consistent (a frozen domain has zero flux / λ-work, so its
`E_domain` is preserved bit-exact across save/load); the global invariant is the plain sum
over live domains; a single domain whose books drift localizes a bug to that domain.

---

## 4. How we got from problem to solution (the throughline)

1. **Symptom → structure.** "Paging explodes" was reframed from a paging bug into the
   *universal stiff-potential seam problem*, specialized to a moving seam between rigid,
   ephemeral-atom bodies.
2. **Magnitude vs. discontinuity.** The instability split into two orthogonal needs: a
   **bounded core** (kill the `r→0` infinity) and a **smooth time-introduction** (kill the
   appear/disappear jump). This separated "force limiter" from "λ ramp" and showed both
   are needed.
3. **Heal vs. prevent.** Two mechanisms — soft-introduction (heals) and time-gradient
   (prevents) — proved complementary, mapped to two different seam types
   (construction/procedural vs. world boundary).
4. **The energy question forced a reframe.** Asking "does the time-gradient lose energy?"
   exposed a theorem: absorbing ⟺ non-conserving. So for a *window* the goal is not
   conservation but **accounting**.
5. **Accounting → extended system.** "Account for energy, don't lose it" is exactly the
   Nosé reservoir-variable idea — which itself grew from the same time-rescaling intuition
   we started with. The loop closed: the original metaphor and the rigorous fix are the
   same object.
6. **Realization → Langevin.** Among extended-system options, the Langevin buffer won on
   GPU-locality and on *being dissipative*, which a boundary wants. `γ(x)` became the
   honest, energy-booked version of "time slows at the edge."
7. **Granularity → per-domain ledger.** Finally the books were localized to the domain
   (the paging unit), yielding a paging-consistent, bug-localizing invariant.
8. **Reframe to the concrete pain → collapse.** Naming the *actual* pain —
   movement-induced overlap velocity in a **closed** world — collapsed most of the stack:
   with no energy sink to build, a static frozen skin (or simply not paging) cures it
   minimally. The elaborate machinery proved to be the right answer to a *more ambitious*
   (open-world, energy-faithful) framing, not to the present pain.

**The throughline:** *each answer reframed the next question* — symptom → seam structure →
magnitude/discontinuity split → heal/prevent → energy theorem → accounting → reservoir
variable → local realization → per-domain books → **closed-vs-open**. The last reframe is
the most practically important: it reveals the present pain needs only the simplest branch
(§3.A), and the rest of the stack (§3.B) is earned only by an open, endless, or
energy-faithful world. Match the boundary to whether the world is open or closed.

---

## 5. Open questions / caveats

- **Open ledger on a moving frontier.** When the band's membership changes (molecules
  crossing in/out as the camera moves), the per-domain invariant gains open flux terms —
  it is an *open balance*, exact only while membership is fixed.
- **Impedance matching.** `γ(x)` must ramp *smoothly* over a band of a few cutoff radii; an
  abrupt profile reflects (the same anti-reflection requirement as a graded sponge). Tune
  so a test pressure pulse does not visibly reflect.
- **Thaw rate ∝ camera speed.** A fast camera thaws frozen matter quickly → less
  reconciliation budget; widen the band or cap camera speed if artifacts appear.
- **λ requires the bounded core.** Restated trap: `λ × hard-LJ` does not tame deep
  overlap; λ must ride on the bounded / soft core.
- **`NEWTON_LAW_ENABLED = false`.** The off-by-pairs asymmetry is harmless in the bulk but
  becomes a real energy source at any `s_i ≠ s_j` / `γ_i ≠ γ_j` gradient; the Langevin
  ledger captures it, but be aware it is there.
- **Rotational temperature.** The buffer must thermostat angular DOF (via `I`, `ω`) as
  well, or rigid-molecule rotational temperature drifts.

---

*Status: closed-world default IMPLEMENTED; open-world stack pre-implementation.*

- *Closed-world default (§3.A) — **implemented 2026-06-26, reported working**, and lighter
  than the sketch above: the freeze lives entirely inside the **molecule integrator** as a
  per-molecule condition — **no separate skin-layer structure was needed**. Save/load
  already persists velocity and acceleration (linear + angular), so freeze = pause worked
  as-is.*
- *Open-world stack (§3.B) — optional, for endless / energy-faithful worlds: λ machinery is
  largely in place (needs a λ-tick kernel); the Langevin O-step, `γ(x)`/`s(x)` profiles,
  and the five-term per-domain ledger are the additional pieces.*
