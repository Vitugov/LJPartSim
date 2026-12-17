# Reference: domains, chunks, windows and the interaction system

Status: reference document (2026-07-09). Not a plan and not a spec — a
description of how the spatial system is built and how to work with it
correctly. Terms and constants are taken from the code; where they disagree,
the code is right.

---

## 1. Constitution: co-designed constants

The whole spatial system rests on a few constants chosen JOINTLY — one cannot
be changed without revisiting the others:

| Constant | Value | Meaning |
|---|---|---|
| `CHUNK` | 12.5 Å | atom of spatial discretization |
| Domain | 75×75 Å = 6×6 chunks | unit of ownership and paging |
| `GUARD` | 0.5·σ_min ≈ 1.278 Å | motion margin: the maximum change of a pair's MUTUAL distance in one update (velocity limits are DERIVED from it) |
| `σ_max` | (CHUNK − GUARD)/2.5 ≈ 4.49 Å | maximum allowed σ — derived so that... |
| `MAX_DISTANCE` | 2.5·σ_max + GUARD = CHUNK | ...the interaction reach, INCLUDING motion within an update, does not exceed ONE chunk |
| Molecule radius | < CHUNK (strictly) | a site is no farther than a chunk from the molecule's center |

Consequences of the constitution:
- **a 3×3 chunk scan is always sufficient**: everything a site can
  interact with within an update lies in its chunk and the eight neighbours;
- **a Verlet list built once per update is complete for the whole update**:
  GUARD guarantees that no pair can come closer from beyond cut+skin;
- **a molecule touches at most 4 domains** (radius < chunk < half a domain).

## 2. Domains

- A molecule is owned by the position of its center (COM). Once the center
  crosses the boundary, the molecular prep (transfer) hands it over to the
  neighbour.
- The set of active domains is managed by InfiniteGpuWorld; **the igw
  contract: the active lists of both layers of the two-layer world are
  IDENTICAL** (the whole simulation rests on this, including the DORMANT
  classification of mech bodies).
- Molecule slots within a domain are NOT stable: every prep re-sorts them
  (canonical layout D1a — a slot is a pure function of the state bits).
  Identity across updates is only the position bits or `tracked_id`
  (see tracked_molecules_design.md).
- Along the edge of the active zone there is a frozen skin: its molecules are
  pinned and serve as a wall; membership in the skin is computed
  ARITHMETICALLY from the position (`pos_to_chunk_coords_raw`), no sorting
  needed.

## 3. Chunks

6×6 per domain, 12.5 Å. Roles:
- the cell of canonical sorting (chunk-sort in the molecular prep);
- the unit for building windows (a window = a rectangle of chunks);
- the step of the neighbourhood scan (the 3×3 ring — sufficient by the
  constitution).

A chunk is the UNIT OF REACH DISCRETIZATION: "1 chunk = 1 interaction
step". All visibility estimates in the system are integer chunk arithmetic
(see §5).

## 4. Windows: H0 / H1 / H2

A window = a domain + N extra layers of chunks (`WinGridConfig<N>`):

| Window | Size | What it contains | Who builds it |
|---|---|---|---|
| H0 (`DomOps`) | 6×6 | the domain itself | — |
| H1 (`WinH1Ops`) | 8×8 | +1 layer | site windows (LJ sites, charge sites) |
| H2 (`WinH2Ops`) | 10×10 | +2 layers | the MOLECULAR window (IWBuild, the final step of the molecular prep) |

**Why H2 = exactly 2 layers**: site reach (1 chunk) + molecule radius (1
chunk). H2 must contain every molecule that can reach, with a SITE, into the
one-chunk zone around the domain. Hence the main guarantee: **in the zone
"domain + 1 chunk" there are no partially visible molecules — any site there
belongs to a molecule that lies entirely within H2, with its full pose**.

**H2 is the only molecular source**; all site representations are derived
from it:
- the LJ site window: `BuildMolWindowRefs → BuildLJHistograms →
  BuildLJScatter` (sites are computed from the poses of the H2 molecules and
  laid out into chunks by the positions of the SITES);
- the Coulomb charge window: `build_charge_window_kernel` (the same, for
  charge sites);
- the reaction snapshot (current pipeline; removed by the collision plan).

The window layout is canonical (D1b): a slot in the window is a pure function
of the state bits; **the sites of one molecule are ADJACENT in the window**
(Task B) — per-molecule reductions run over a contiguous range, a
deterministic order for free.

**Reverse addressing**: every chunk of a window carries
`chunks_loading_info` (the neighbour direction + the start index in the
source) — from a window slot one recovers the address (owner domain, molecule
slot). This is the `win_src` pattern.

## 5. The PairList family (formerly Verlet lists)

"Who interacts with whom" is a single family of structures (canon since
package 4, owner 2026-07-14). The PURPOSE is unified, not the structure:

| Structure | Was | Granularity | Record semantics |
|---|---|---|---|
| `BasePairList` | Verlet list | per-SITE, up to PARTNERS_LIMIT | every record = a real pair (forces are computed for all) |
| `SystemsPairList` | "notes" K1 | per-MOLECULE, ONE candidate | becomes a pair after the consumer checks reciprocity (X1/K2) — §6 |
| `ChargePairList` | charge-Verlet | per-charge-site | the Coulomb analogue of base |

BasePairList:
- per-site, partners within radius cut+skin; limit `PARTNERS_LIMIT` = 132
  (name kept — owner's decision), packing 6 per word (10-bit deltas). Two
  consumers: the force pass and the SystemsPairList fold K1 — evolving the
  packing affects both.
- Built once per update (after Stage), valid for the whole narrow loop
  (GUARD).
- Single-molecule pairs are excluded at build time.
- The build kernel (`BuildBasePairListOperation`, formerly
  `BuildVerletList`) is perf target no. 1 (25–28% of an update): attaching
  side outputs to it is forbidden.

## 6. The main principle of working with the system: discovery by windows, work by references

**Windows are for DISCOVERING the neighbourhood. References are for working
with what was found.**

A window gives a geometric search (who is nearby?) in a guaranteed-complete
zone. Once a neighbour is found, the fold yields a DIRECT REFERENCE (owner
domain, slot) — and it pierces the staging boundaries: through the reference
the real data is read from another domain, wherever the molecule stands (the
neighbour pointer table is available to every kernel). Precedents: snapshot
gather (COM velocity of the source), the reaction executor
(`source->molecules`), the tracked table (one id → an address), the collision
"notes".

**The "notes" pattern for two-sided questions** (reciprocity, reservation —
any question where a CHOICE by both sides is needed; the collision instance of
the pattern = `SystemsPairList`, §5):
1. Pass 1: SITES are processed by the owner of the AREA (only it has the
   site's full Verlet list); the contributions of the sites of one molecule
   (up to 4 domains + warp cuts) are folded into the "note" of the owner
   molecule. For order-insensitive folds (minimum) — a packed 32-bit
   atomicMin `(dist²_q16 << 16) | ref16` (deterministic: min is commutative
   and idempotent; the reference direction is re-based into the coordinate
   system of the reader-owner; an empty note = 0xFFFFFFFF); for sums —
   int atomics (D2). In-warp aggregation over adjacent sites (D1b) is an
   optimization of atomic pressure.
2. Barrier = a kernel boundary on the stream.
3. Pass 2: each domain follows the address from the note of ITS molecule and
   READS the partner's note from the workspace of its owner. Both sides read
   the same two notes → a byte-identical verdict without communication.

The anti-pattern this replaces: trying to compute the choice of ANOTHER
molecule from one's own window — at the edge it is truncated, and it cannot
be done honestly; such attempts produce false visibility constraints.

## 7. Rules for new features (checklist)

1. **Do not scan the world — consume windows.** Neighbourhood search = 3×3
   over the chunks of a ready window; if the window you need does not exist,
   think about whether your representation can be derived from H2 (like the
   site windows).
2. **Write only for your own.** A kernel mutates only the molecules of its own
   domain (the seam contract); the sanctioned exceptions of cross-layer /
   cross-domain writing are few, declared, and must be ORDER-INSENSITIVE
   (int-atomicAdd of the force bus, atomicMin of the pairing notes, mirroring
   of tracked twins on a serialized stream).
3. **Do not keep a slot across updates.** Slots die in every prep; identity is
   the position bits or tracked_id.
4. **A two-sided question — only by the notes scheme** (§6), not by
   recomputing the other side.
5. **The reach of a new interaction ≤ a chunk** — otherwise the constitution
   (§1) is revisited, an event of redesign level.
6. **Accelerations — only through `encode_accel`** (int32 bus, clamps,
   determinism); new accumulating fields follow the same pattern.
7. **Every path that creates/copies a molecule initializes ALL of its
   persistent fields** (a stale slot = silent corruption: tracked-table
   phantoms, garbage energy). Transient per-prep fields, on the contrary, are
   reset centrally (writer-owns only for the persistent ones).
8. **Caps — a clamp + a gpu_log marker**, tests scan the markers.

## 8. Pocket visibility cheat sheet

For a domain D (chunk arithmetic, all steps ≤ 1 chunk by the constitution):

| What is needed | Where it is guaranteed to be |
|---|---|
| Whole molecules (full pose, all sites) | COM in D+2 (H2) |
| Any site as a position | in D+1 (its molecule ∈ H2) |
| The full neighbour list of a site | a site of one's own molecule (the windows were built for this) |
| The choice of another molecule | do NOT compute — read the note at the owner (§6) |
| Molecule data by reference (domain, slot) | always, no distance limits |
| The partner of the note of one's own molecule | ≤ 3 chunks deep into the neighbour (1 radius + 1 reach + 1 radius) |
