# Divergence of window positions at domain seams — problem description and strategic fix

*Status: candidate problem for a separate task (recorded 2026-07-22
while analysing the thermal channel of the bond patch; the bond package is NOT gated by it —
its lot and verdicts are formulated through home bits and the canonical frame).
All code references were verified on 2026-07-22.*

## The problem in essence

Window (H1) positions of sites are built by rebasing foreign molecules across the seam:
75.0f is added to the home float position, and this addition
**is rounded before** quantization to int16 of the window grid. Two neighbouring
domains rebase **different** ends of a seam pair, so the same
pair in the two windows has deltas that diverge by ±1 quantum at the
rounding thresholds. Consequence: the distance between two potentials, computed
from window positions, is NOT bit-identical in neighbouring domains. This is an old,
known and documented property ([bond_canonical_frame.cuh:14-16](../Sim/physics/bond/bond_canonical_frame.cuh)),
and it systematically injects micro-divergences into all systems
that read windows; every new feature of the class "both sides must decide
identically" has to build workaround machinery (the canonical frame,
seam templates). Strategically it should not be this way: the divergence is cured
at the root by fixing the representation / the order of quantization.

## Three layers of positions — and where the divergence lives

**Layer 1: home positions of molecules (mol_pos_t = float2, local
to their domain).** The same molecule at home has x ≈ 54, and in the
neighbour's window x ≈ 54+75 or 54−75. The home bits themselves are a single truth:
a molecule has one home and one writer.

**Layer 2: pair math from home bits — there is NO divergence if
the template is observed.** There are two precedents in the code:

- **Seam exchange template** ([exchange_phase.cuh:148-160](../Sim/physics/energy/exchange_phase.cuh)):
  "locals are subtracted FIRST, the seam offset is added AFTER". Side
  A computes (B_loc − A_loc) + 75·dir, side B computes
  (A_loc − B_loc) − 75·dir — IEEE subtraction and addition are exactly
  antisymmetric, so the two vectors are exact negations, and r² after
  squaring coincides bit for bit. Any other grouping
  (first add 75 to one of the positions, then subtract) breaks
  exactness — recorded as LOAD-BEARING GROUPING with a tripwire in
  energyledger (seam leg).
- **Canonical frame of bonds** ([bond_canonical_frame.cuh](../Sim/physics/bond/bond_canonical_frame.cuh),
  decision В2): both evaluators build site positions from home bits,
  order the ends by a canonical key (tag, ord, Δdom), shift the
  upper end by 75·Δdom (multiplication of a small integer by an exactly
  representable constant is exact) and subtract — identical inputs +
  an identical expression tree = identical bits in any domain.

**Layer 3: window positions (lj_pos_t = int16-quantized,
[base_types_declaration.h:52](../Sim/data_set/structures/base_types_declaration.h)) —
the divergence EXISTS.** Quote from [bond_canonical_frame.cuh:14-16](../Sim/physics/bond/bond_canonical_frame.cuh):

> «The window positions are NOT [bit-identical] (**pos + 75.0f rounds
> before the lj_pos_t quantization — per-frame deltas differ by a quant
> at the threshold**); the HOME bits of both molecules ARE the shared
> truth.»

The mechanism step by step: the window of domain A stores a foreign molecule as a float sum
(pos + 75.0f) — this addition is rounded — and only then quantizes to
int16 of the window grid. The window of domain B stores the same molecule without a rebase.
For a pair on a seam the two windows rebase different ends → at the rounding thresholds
the deltas diverge by ±1 quantum (int16 over ~117 units → quantum ≈ 0.0018
units).

## Who suffers from it today

1. **Forces of seam pairs**: each domain computes forces for its molecules from
   its own window → the two halves of one seam pair receive a force from slightly
   different r (±quantum). The asymmetry is tiny, but it is systematically
   injected at every seam on every update. (Determinism D1 stays
   intact: the divergence is inter-frame, not inter-run.)
2. **Formation argmin** — works on window positions, the desync
   is declared benign (a lost round,
   [1_bond_formation_notes_operation.cuh:38-41](../Sim/physics/bond/resolve/1_bond_formation_notes_operation.cuh)).
3. **Any binary verdict** must NOT touch window positions —
   hence the tax: every new feature of the class "both sides must decide
   identically" needs a canonical frame or hashing of raw bits.

## Strategic fix ("it should not be this way") — two paths

The scatter lives in one place: **the float rebase before quantization** in
the construction of window positions (UpdateLJPositions). Hence:

**Variant Б (targeted, recommended):** choose the quantum of the window grid
so that the domain width is an **integer number of quanta** (now
75/quantum ≈ 42130.3 — not an integer; adjust the LJ_POS_* bounds so that
it becomes exact, e.g. 40960 quanta per 75 units), and in
UpdateLJPositions **quantize BEFORE the rebase** on the world grid, and do the rebase
as integer addition of quanta. Then the window position of a molecule is
bit-identical in all frames → the divergence dies for all
consumers at once: seam forces become symmetric, the argmin —
exact, future binary verdicts — free (the canonical frame
stays as insurance, but ceases to be a necessity). Cost:
a fix of one op + the bound constants + regeneration of goldens (a change of
representation bits — with an explanation in the commit). Perf is neutral.

**Variant А (epochal):** switch the home positions themselves to
integer fixed-point (int32, quantum 75/2³¹ ≈ 3.5e-8 — this is MORE PRECISE than
float32, whose ulp at the domain edge is 7.6e-6). Kills the class at the root and
simplifies all the "bits-as-identity" machinery (reaction identity,
mech rebind, D1-layout), but this is a refactor of the position representation across
the whole engine, LMOL, all tests — a separate epoch. Variant Б gives
practically the whole gain for a fraction of the cost.

Recommendation: variant Б as a separate task (the bond package does not gate it);
variant А — a recorded option in case strict cross-frame
precision is ever needed in the home bits as well.
