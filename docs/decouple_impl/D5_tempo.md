# Step D5 — simulation tempo: speed limit + rate readout (no health feedback yet)

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). Staging: `… D4 → D5 → (D6)`.

> **STATUS: IMPLEMENTED (2026-07-02) — C++ verified; Unity verification pending
> (user). SCOPE REDUCED vs the design (user decision): the render-health signal +
> AIMD auto-pacing are DEFERRED (contingency below) — the manual speed-limit cap
> + tempo readout shipped first; measure free-run on real scenes.**
>
> Verified: build clean; SimTests A/B golden PASS; `time 5` = 8.30 ms/Update
> (make_step path unpaced, unchanged); `playpause` smoke gained a capped phase —
> limit 100 integrations/s → measured EXACTLY 100 over 2 s, Pause returns promptly
> under the cap (responsive bounded wait); `simulation.log` clean. Implemented as
> specced; the unit contract was revised twice at the user's final review (see the
> Unit row) — final: int integrations/s both ways.

## Why the reduced scope (the health-signal discussion)

Can a sim that saturates the GPU hurt Unity's render? In principle yes: CUDA
stream priorities order only CUDA work; shaders/Present live in the WDDM-scheduled
graphics queue (the design's own note). In practice three mitigations make it
plausibly mild: our kernels are SHORT (µs–ms → frequent preemption boundaries,
graphics interleaves well), bounded in-flight (K=2) caps the queued backlog, and
empirically Play-mode free-run on the dev machine has not produced render
degradation. So the feedback loop is medicine for a disease not yet observed —
the design's own A/B intent says measure first. If heavy scenes DO show render
starvation in free-run, add **D5b**: an atomic frame counter/timestamp in
`UnityBufferFiller::render()` + AIMD throttling in `TempoController` (speed up
while the render interval holds the floor, multiplicative back-off on misses),
auto-disabled when no render is registered (SimTests/headless).

Bonus of the cap regardless: a laptop GPU is not pinned at 100% for invisible
progress.

## Decisions (locked)

| # | Decision |
|---|---|
| Unit | **REVISED TWICE at final review (user): plain `int` INTEGRATION timesteps/s both ways.** `SimAPI_SetSimulationSpeedLimit(int integrationsPerSecond)`; one update = NARROW_PHASE_ITERATIONS (10) integrations and the loop paces whole updates → the effective cap/readout are quantized to updates (100 → 10 updates/s). Setter and readout share the unit — simplest interface; presentation is the client's job. (Dropped along the way: the normalized double 1.0=100 updates/s, then plain updates/s.) |
| Default | `INT_MAX` → interval = NPI/INT_MAX ≈ 5 ns → free-run, NO special case. `value ≤ 0` → warning + ignored (freezing is Pause's job). |
| Readout | `SimAPI_GetSimulationSpeed()` → int, integrations over a sliding 1-second window (= updates in window × NPI; counts ALL sim ticks — Running and make_step; refresh does not count, it advances no physics). Decays to 0 within ~1 s of the last tick. Same unit as the setter. |
| Ownership | `TempoController` is a member of `SimulationController` (the original architecture-map nesting). The placement concern (make_step must not be paced) is resolved by SPLITTING the entries, not the ownership: `update()` stays unpaced (make_step / SimTests untouched); the Running loop asks `timeUntilNextTick()` and waits itself. |
| Pacing wait | NOT a blind sleep: the owner does a **bounded cv-wait on the inbox** until the tick deadline (sliced ≤10 ms; ≤1 ms while a rebuild is in flight) — any post wakes it immediately, so commands (Pause/camera/spawn) stay responsive under any cap. `TempoController` = schedule math only; the waiting stays in `MainController` (it owns the inbox). |
| In-flight K | Stays **2** (questioned by the user): K=2 is the minimal no-idle value — the host enqueues tick i while i−1 executes; K=1 would insert a per-tick submission bubble (host wake + enqueue latency), negligible on heavy scenes but up to tens of % on light ones. |
| Transport | New latest-wins register `speedLimit` in `CommandInbox` (owner-thread mutation of tempo state; tempo members stay non-atomic except the readout). |
| Cap semantics | **REVISED (accuracy bug fix, user-reported):** FIXED deadline grid `next += interval` + anti-windup (catch-up debt clamped at ONE interval, so a stall — pause/save/load — resumes with at most one early tick, no burst storm). The original `next = max(now, next) + interval` "no catch-up" scheme leaked the cv wake latency (~1–1.6 ms/tick, Windows timer quantum) into EVERY period: 1000 integrations/s measured ~860, 1500 → ~1200, 5000 → ~3200 (period = interval + latency). With the grid, a late wake shortens the NEXT wait → the AVERAGE rate equals the cap exactly while the overshoot stays under one interval. Verified: cap 1000 → measured 1010 (window quantization ±10). Residual limit: caps whose interval < the wake overshoot (≳5–10 k integrations/s) still undershoot (debt clamp); a spin-tail wait is the escalation if ever needed. `setSpeedLimit` still clamps a stale far-future deadline. |
| Windows timers | `wait_until` precision = the process timer quantum (~1 ms under Unity; ~15.6 ms in a bare console). The grid fix makes the AVERAGE exact regardless, provided overshoot < interval; the SimTests smoke sets `timeBeginPeriod(1)` around its cap phase so the assert is sharp. |

## Pieces

- **`TempoController`** (`tempo_controller.h`, header-only pure host; filter
  `2_Orchestration\3_Controllers\SimulationController`): `setSpeedLimit(units)`,
  `timeUntilNextTick()`, `tickDone()` (advance deadline + rate window: deque of
  timestamps pruned to 1 s, size published to an atomic + last-tick timestamp),
  `ticksPerSecond()` (any thread; 0 when stale).
- **`SimulationController`**: member `TempoController m_tempo`; `update()` calls
  `m_tempo.tickDone()` at the end; thin forwarders `setSpeedLimit` /
  `timeUntilNextTick` / `ticksPerSecond`.
- **`CommandInbox`**: `postSpeedLimit`/`takeSpeedLimit` register +
  `waitForActivityUntil(deadline)` (cv `wait_until`; consumes the activity flag
  only when it was set).
- **`MainController::run`** Running branch: `wait = sim->timeUntilNextTick(); if
  wait > 0 → inbox.waitForActivityUntil(now + min(wait, slice)) else sim->update()`.
  Registers section routes `speedLimit` → `sim->setSpeedLimit`.
- **`Sim` / `sim_api`**: `SimAPI_SetSimulationSpeedLimit(double)` (posts the
  register), `SimAPI_GetSimulationSpeed()` (reads the atomic readout via
  `SimulationController`).
- **Smoke**: `playpause` gains a capped-run phase — limit 0.1 (=10 updates/s),
  Play ~2 s, `GetSimulationSpeed` ∈ (0, 15] — plus a free-run speed printout.

## Verification

- Build clean; SimTests A/B PASS; `playpause` (incl. the capped phase) PASS;
  `time 5` unchanged (make_step path unpaced); log clean.
- Unity (user): speed limit slider works; readout sane; Pause/camera responsive
  under a low cap; free-run behaviour unchanged.
