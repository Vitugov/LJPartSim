# Step D4 — camera hybrid at render (fresh / clamp / hold)

Part of the decouple effort (`../decouple_sim_render_decisions.md`,
`../decouple_sim_render_design.md`, `architecture.md`). Staging: `… D3 → D4 → D5 …`.
Predecessor: D3 (deferred rebuild; `set_camera` stamps on successful swap only).

> **STATUS: SPEC locked with the user (2026-07-02) — his policy, refined jointly.
> Implementation follows in the same session.**

## Why now / the trigger

After D3, `set_camera` (the snapshot's applicability stamp) updates only at swaps
(= domain-boundary crossings), and the render fill transforms directly by it
(the B3 interim) → **the picture panned in one-domain jerks** (user-reported).
Instead of diluting the stamp semantics back (stamping on no-change rebuilds),
the fix is the D4 camera hybrid at the render side — where the design always
intended it — with a **richer policy than the design's binary fresh/hold**.

## Policy (locked; per-axis, world units; W/H = domain size)

```
disp = world(view_camera) − world(set_camera)          // fresh vs the stamp
1. |dx| < margin·W  AND |dy| < margin·H   → transform by view_camera (fresh)
2. |dx| < rect.w·W/2 AND |dy| < rect.h·H/2 → transform by set + clamp(disp, ±margin per axis)
3. otherwise                                → transform by set_camera (hold)
```

- **Case 1 — smooth pan.** Coverage = view(set) + a `render_margin` ring of
  domains, so any center shift ≤ margin·domain keeps the viewport inside the
  coverage **regardless of viewport size** (no viewport math, no zoom edge case
  — the user's margin-based bound replaced an earlier viewport-derived safe zone).
- **Case 2 — follow to the edge.** Cases 1↔2 are CONTINUOUS (case 1 is the clamp's
  identity region): the view follows the pan as far as the coverage allows and
  waits at the ring edge for the next snapshot.
- **Case 3 — teleport freeze→cut.** Beyond half the coverage the clamped edge
  view is mostly irrelevant; hold the coherent old frame until the deferred swap
  publishes a snapshot whose stamp is near the fresh center (→ case 1, cut).
- Known discontinuity at the 2↔3 boundary (clamp-edge → old center, ≤ margin
  jump-back): unreachable in normal pan (rebuilds keep the disp < margin) and
  skipped instantly by real teleports; add hysteresis here if it ever shows.
- No fresh camera yet (before the first `UpdateCamera`) → `set_camera` (as today).

Smoothness becomes **render-fps** (the fill runs every render frame with the
latest stored view camera) — better than the pre-D3 behaviour, which was
publish-rate-bound; paused pan is smooth with NO republish (the owner's paused
refresh remains responsible only for EXTENDING coverage via rebuilds).

## Mechanics (locked)

- **Fresh-camera channel:** `UnityBufferFiller` STORES the latest view camera —
  `setViewCamera(worldX, worldY)` called from `Sim::updateCamera` (both API entry
  points run under `g_api_mutex` → no new synchronization; the render call does
  not rely on `UpdateCamera` arriving every frame). The CommandInbox is NOT used
  (owner-side transport; the render side never touches it).
- **Policy on the host** in `render()`: a small pure helper resolves the transform
  camera from `{meta.set_camera, meta.viewed_rect, meta.render_margin}` + the
  stored view camera, and the result is substituted into the LOCAL `meta` copy
  passed by value to the kernels → **the fill kernel is unchanged**; producer /
  controller / snapshot format untouched.
- D4's "widen Viewed to view + render_margin" item has been in place since B2
  (the publisher's rect); D3 already stamps `set_camera` on swap only. This step
  therefore **closes D4**.

## Wiring

- `unity_buffer_filler.{h,cu}` — `m_view_camera` (+valid flag), `setViewCamera`,
  `resolveRenderCamera` helper, meta substitution in `render()`.
- `Sim.cu::updateCamera` — forward the fresh camera to the filler.

## Verification

- Build clean; SimTests A/B PASS (render-only change); `playpause` smoke PASS;
  log clean.
- Unity (user): smooth sub-domain pan (Running AND Paused); fast pan follows to
  the coverage edge; teleport = freeze → cut; zoom unaffected.
