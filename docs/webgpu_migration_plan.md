# WebGPU migration — pilot plan (draft 2026-10-22)

**Status:** DRAFT for the owner. Nothing here is decided until the owner signs off
on §8.

**Basis:** `docs/webgpu_portability_audit.md`.

## 0. Goal and fixed decisions

**Goal:** ONE library codebase that runs in the browser (and natively) on every
device class. Owner decisions, 2026-10-22:

- CUDA is retired. It stays only as a frozen reference oracle until parity, then
  it is deleted.
- The Unity client is retired. The new client is TypeScript + WebGPU rendering +
  HTML UI.
- One library. Different games or device classes differ by a **world profile**
  (world size, active-domain capacity, density, features), not by code.
- Multiplayer, if ever, is server-authoritative. Cross-vendor bit identity is
  not required; same-device determinism (D1/D2) is.

**Target stack (to be confirmed by the pilot):**
- C++20 host;
- WebGPU through Dawn — natively: D3D12/Vulkan/Metal, which also serves a future
  Linux server; on the web: Emscripten + emdawnwebgpu, with the simulation in a
  Web Worker;
- shaders in WGSL or Slang→WGSL. This is chosen by the bake-off in §3.

## 1. Pilot scope

The pilot answers one question: **does the plain pipeline run correctly,
deterministically and fast enough on WebGPU across the device classes?**

**In scope.** A plain world, 1 layer, energy exchange OFF, a fixed set of
domains (e.g. 7×7, no paging), UniformFill worldgen (host code reused). It
covers:
- **Molecules prep** (6 kernels): PrepareTransfer, TransferMolecules,
  ChunkHistogram, ScatterMoleculesByChunks, BuildMoleculesIW, BuildMolWindowRefs.
- **LJ prep** (6): histograms, offsets, scatter, spatial indices, type/λ,
  UpdateLJPositions.
- **Pair lists:** BuildBasePairList.
- **Loop ×10:** Integrate, Zero, LJInteraction.
- **Trailing prep:** the same molecules-prep kernels, a second time.
- **Energymeter minimal:** MeterZero, MPass, PPass and Finalize. This is the
  probe for the int64→(lo,hi) technique and the NVE gate instrument.
- **Snapshot gather + a point renderer** in WebGPU (proof that the render path
  needs no interop).

That is ~20 kernels, about 54 dispatches per update — the "plain 1 layer" column
of the audit.

**Out of scope:** paging, two layers, bonds, reactions, fields, mech,
thermostat, save/load, UI, the editor.

## 2. Pilot work packages

### P0 — Harness and builds

- **CMake** for the pilot (Emscripten has no MSBuild). Targets:
  - `pilot_native` (Dawn, Windows);
  - `pilot_web` (Emscripten, wasm threads; needs COOP/COEP on the dev server).
- **A `test_out/`-compatible dump format,** so the CUDA side (SimTests) and the
  pilot can be compared with the same tools.
- **An adapter-limits telemetry page:** a tiny web page that prints
  `adapter.limits`, features and subgroup size min/max. It runs on every device
  available to the owner and is cheap to send to others. This answers the
  32 KiB question with data.

### P1 — Arena and data model (pilot subset)

- **ContentPool** (fixed-stride `Domain` slots), **AccumPool**
  (`atomic<i32>` x/y/ang), **AuxPool**, **PairListPool** (`vec2<u32>`),
  **SlotMeta** (neighbours + slot base), and lookups in a **uniform** buffer.
- **Narrow fields packed into u32 words.** The host reads and writes them through
  one packing header; the packing layout is shared between host C++ and WGSL by
  generation from ONE description. The `.sdef` codegen precedent applies.
- **`mol_ref` / window refs keep their encodings;** only base addressing
  changes.

### P2 — Kernels

The port follows the ring order and is validated kernel by kernel (§4, G1).

**Design rules (normative for the whole migration):**
- Workgroup size ≤ 256.
- Workgroup memory ≤ 32 KiB, with every >16 KiB kernel listed in a table, in
  case the owner picks a 16 KiB floor (§8 Q1).
- Shared-memory diets from the audit:
  - `BuildLJHistograms`: u8 hist + lookups out → ~16–20 KiB;
  - `BuildBasePairList`: pairlist_info straight to global;
  - `LJInteraction`: lookups to uniform.
- Force aggregation: variant A (encode per site + one i32 `atomicAdd` per site).
  Variant B (a segmented workgroup reduction) is implemented ONLY if A loses
  more than ~15% on LJInteraction.
- Scans use workgroup memory; no subgroup dependency on the correctness path.
- 64-bit accumulators become (lo, hi) u32 pairs with an atomic carry. The meter
  runs in f32 with per-contribution quantisation.
- No float atomics. Canonical rank on every layout path (the D1 rules carry
  over unchanged).

### P3 — Fusion experiment (cheap, high value)

Measure the dispatch count and CPU encode time before and after:
- Zero folded into Integrate;
- the ChunkHistogram+Scatter one-workgroup chain.

This calibrates how far fusion has to go for the full 2-layer feature scene
(~260–315 dispatches today).

### P4 — Browser and device runs

| Device class | Example |
|---|---|
| Owner desktop | RTX — Dawn native AND Chrome |
| Integrated GPU | Intel or AMD |
| Mid-range Android | Adreno or Mali, Chrome |
| iPhone | iOS 26 Safari |
| Mac | Apple Silicon, if available |

## 3. Shader-language bake-off (inside P2)

Two kernels — `LJInteraction` (the hot loop) and `ScatterMoleculesByChunks`
(layout, canonical rank) — are written twice:
- (a) hand WGSL plus a minimal host-side generator for the constants and
  layouts;
- (b) Slang compiled to WGSL.

| Criterion | Weight |
|---|---|
| Generated WGSL performance vs hand WGSL (Dawn native, RTX + iGPU) | high |
| How the template framework (`SharedLayout`, grid maps, operation concept) maps | high |
| Toolchain cost (build integration on Windows + Emscripten, compile errors) | medium |
| Ability to keep config constants as pipeline `override`s (world profiles) | medium |

The decision is recorded in this file; the rest of the pilot uses the winner.
Slang's CUDA target is NOT a criterion: CUDA is being retired.

## 4. Gates (go / no-go)

The thresholds are PROPOSALS. The owner sets the final numbers (§8 Q2).

| # | Gate | Measure | Proposed pass |
|---|---|---|---|
| G1 | Kernel parity | Each kernel vs CUDA on a frozen input dump: integer outputs (histograms, scatter order, pair lists as sets, IW) **exact**; forces/accelerations within a documented ULP envelope | exact / envelope met |
| G2 | Physics | NVE energy drift over the standard plain scene, measured by the pilot's meter | within the existing CUDA plain-NVE bar |
| G3 | Determinism | Same device, 2 runs (in-process and cross-process): dump `cmp` | bit-identical |
| G4 | Throughput, desktop | ms/update, plain scene, RTX: Dawn native and Chrome vs CUDA | Chrome ≤ 2.0× CUDA |
| G5 | Dispatch overhead | CPU encode+submit time per update in Chrome (plain, 1 layer); extrapolation to 2 layers / all features with the P3 fusion factors | ≤ 15% of the update budget at 100 upd/s |
| G6 | Device coverage | Runs and passes G2/G3 on every P4 device; record the adapter limits | all devices run |
| G7 | Mobile scale | The largest plain world sustaining 30 upd/s on the mid-range Android and the iPhone | recorded (not pass/fail — it feeds the mobile world profile) |

**No-go handling.** A failed gate is diagnosed before any widening of scope.
Stand discipline applies: check the pilot itself first (dump format, frame
registration, timing method), then the port.

## 5. Deliverables of the pilot

- The pilot code (new top-level directory, e.g. `WebPilot/`, CMake). The
  existing solution is untouched.
- `docs/webgpu_pilot_report.md`:
  - gate table;
  - device/limits matrix;
  - bake-off verdict;
  - fusion numbers;
  - a corrected cost model for the full migration.
- Raw measurement arrays persisted (`test_out/` → npz), plus full tables and
  plots for the owner.

## 6. After the pilot (sketch, not yet a plan)

1. **M1 — Port-readiness.** Done where cheapest; mostly WebGPU-side design, since
   CUDA is retired:
   - `ContentPool` replaces IGW per-page allocations (page = slot range);
   - the wasm host page cache gets an OPFS spill design;
   - device profiles: `activeDomainsMaxCount`, `viewedDomainsMaxCount`, field K,
     `CHARGE_WIN_LIMIT` as profile values.
2. **M2 — Ring completion, plain.** Two layers with batched dispatch, energy
   exchange (X1/X2), paging (async `mapAsync` + OPFS), pause/StageView, save/load.
3. **M3 — Features in ring order**, each with its smoke gate ported first:
   thermostat → fields (float splats become i32 fixed-point) → K0–K2 reactions +
   the tail → bonds (`s_q` (lo, hi), dictionary diet, `BondInteraction` diet) →
   mech → full energymeter.
4. **M4 — Client.** TypeScript app: renderer, camera, inbox commands, then the
   editor. Editor v1 concepts carry over; the Unity code does not.
5. **M5 — Retirement.** CUDA and Unity are removed; the goldens are re-recorded
   per reference device. The commit message explains why (the golden rule in
   CLAUDE.md).

Smoke-gate porting rule: a feature is not "ported" until its SimTests gate has
an equivalent on the new backend and passes there. The CUDA result is the
oracle for physics gates (bars, liq checks, meter identities), not for bits.

## 7. Risks tracked from the audit

| Risk | Where it bites | Mitigation |
|---|---|---|
| A 16 KiB workgroup-memory floor on some target adapter | 12 kernels | P0 telemetry first; diets; tiled fallbacks |
| Per-site atomics slower than warp aggregation | LJ/Bond/Coulomb force passes | Variant B (segmented reduction); optional subgroup path |
| Browser dispatch cost | full 2-layer scene | Layer batching, Z-in-I, prep-chain fusion |
| wasm32 4 GiB host heap vs 47–117 MiB pages | paging | Smaller web `REGION_SIZE`, OPFS spill, memory64 when available |
| Blocking spawn-with-bonds preflight | content editing | Async receipt (the owner's earlier "ticket" idea) |
| f32 meter vs today's double | meter exact cross-checks | Re-derive the identities with per-contribution quantisation |
| Linux browser WebGPU availability | Linux users | Native Dawn build as the Linux fallback |

## 8. Questions for the owner (needed before P0 starts)

- **Q1.** Is 32 KiB workgroup memory + 256 invocations a hard floor (adapters
  below are unsupported), or must the library also carry 16 KiB variants?
  Proposal: decide after the P0 telemetry page has run on your devices.
- **Q2.** Are the gate thresholds in §4 acceptable, especially G4 (≤2× CUDA in
  Chrome) and G5 (≤15% of budget)?
- **Q3.** The pilot lives in a new `WebPilot/` directory with CMake, beside the
  existing MSBuild solution. Is that acceptable? The final library will need
  CMake anyway (Emscripten).
- **Q4.** Which physical devices do you have for P4 (Android model, iPhone
  model, Mac, iGPU machine)?
