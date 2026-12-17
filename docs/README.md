# LJPartSim documentation index

This folder holds the working documents of a solo project, kept as they were written: specifications, design notes, implementation plans, task briefs handed to coding agents, worklogs, and benchmark and profiling reports. Some of them describe states of the code that have since changed, and a status line inside a document can be out of date; where a document and the source code disagree, the source code is the authority. The files stay in one flat folder because source-code comments cite them by name, so this index is the way in: read "Start here", then go to the section for the subject you need.

How to read an entry: link — kind in brackets — the date the document states for itself, if it states one — a one-line description. Kinds used: [spec], [reference], [design] (also concept notes and decision records), [plan], [task brief], [handoff] (the state of an unfinished investigation, written for the next session), [worklog], [report], [passport], [audit] (also code reviews). Briefs and worklogs are listed with their subject, not in a section of their own.

About a third of these documents were written in Russian and were translated into English for publication (December 2026). Labels of stages, variants and decisions keep their original Cyrillic letters — Э4.3, Б′, Д10, О9, item letters such as (а) and (б) — because comments in the source code cite them in that form.

## Start here

These seven documents explain how the engine works today.

- [spatial_system_reference.md](spatial_system_reference.md) — [reference] 2026-07-09 — Domains, chunks, interaction windows H0/H1/H2, the pair-list (neighbour-list) family, rules for new features.
- [phase_contracts.md](phase_contracts.md) — [spec] 2026-10-22 — The update as a state machine: world states, transitions, cache validity, the per-update pipeline.
- [domain_paging_boundary_design.md](domain_paging_boundary_design.md) — [design] — Why rigid molecules are hard at paging seams, and the frozen-skin solution for the streamed world.
- [determinism_chunk_sort_design.md](determinism_chunk_sort_design.md) — [design] 2026-07-07 — Canonical in-chunk ordering by state bits, the first half of bit-exact reruns.
- [bond_physics_spec.md](bond_physics_spec.md) — [spec] 2026-07-16, patched through 2026-07-27 — Bonds from `substances.json` to force formulas: melt degree, force passes, events, energy ledger.
- [decouple_sim_render_design.md](decouple_sim_render_design.md) — [design] 2026-07-02 — Simulation on its own thread: command inbox, snapshot channel to render, Play/Pause/step API.
- [render_buffers.md](render_buffers.md) — [spec] 2026-10-22 — Byte formats of the particle and bond render buffers shared by library, C# and shaders.

The second half of determinism (int32 fixed-point force accumulation) is described in Phase D of `qa_determinism_plan.md`, listed under "Determinism and test infrastructure". There is no separate API reference: the exported C API is declared in [`Sim/orchestration/api/sim_api.h`](../Sim/orchestration/api/sim_api.h).

## Architecture, data layout and storage

Domains, chunks and paging are covered by the first three "Start here" documents.

- [architect_handoff_2026-07-10.md](architect_handoff_2026-07-10.md) — [handoff] 2026-07-10 — Map of the four July consolidation packages; which documents are authoritative and which are history.
- [tracked_molecules_design.md](tracked_molecules_design.md) — [design] 2026-07-09 — Handle table for tracked molecules maintained by the sort; reactions made blind to mech bodies.
- [twolayer_task.md](twolayer_task.md) — [task brief] 2026-07-06 — Two-layer simulation (front and back layer) and the layer-aware API; completed.
- [storage_conformance_task.md](storage_conformance_task.md) — [task brief] 2026-07-05 — Fields and reactions scratch moved into per-domain workspace slots; no allocations after init.
- [type_palette_plan.md](type_palette_plan.md) — [plan] 2026-10-23 — Substance and atom-type limits lifted to thousands without growing kernel shared memory; executed.
- [json-config-and-save-system.md](json-config-and-save-system.md) — [design] — Draft: substance definitions in `substances.json` owned by the library, and the save/load system.

## Update pipeline and phase system

- [phase_restructure_plan.md](phase_restructure_plan.md) — [plan] 2026-07-14 — Package 4: the phase contracts turned into code structure — transition ring, update bracket, pause invariant.
- [phase_restructure_4a_worklog.md](phase_restructure_4a_worklog.md) — [worklog] 2026-07-14 — Step-by-step execution of package 4A, with deviations and findings.
- [phase_restructure_4a_task.md](phase_restructure_4a_task.md) — [task brief] 2026-07-14 — Agent brief for package 4A: reading order, question window, working rules; completed.
- [snapshot_staged_plan.md](snapshot_staged_plan.md) — [plan] 2026-10-22 — Snapshot moved to the Staged state; separate pause transition table. Header says draft, but it is implemented.

## Determinism and test infrastructure

- [qa_determinism_plan.md](qa_determinism_plan.md) — [plan] 2026-07-07 — SimTests restructure, determinism (canonical order, int32 fixed-point accumulators), golden and save/load gates.
- [qa_determinism_progress.md](qa_determinism_progress.md) — [worklog] 2026-07-07 — Step log of executing that plan, written for the acceptance reviewer.
- [position_seam_divergence.md](position_seam_divergence.md) — [report] 2026-07-22 — Window positions of one pair differ by a quantum across domain seams; proposed root fix.

## Benchmarks and profiling

- [kernel_bench_spec.md](kernel_bench_spec.md) — [spec] — Draft methodology for per-kernel timing under Nsight Compute, and the SimTests bench mode.
- [sync_profiling_report.md](sync_profiling_report.md) — [report] — Nsight Systems trace of the Unity client: the GPU idles about half of each frame, and why.
- [measurements/2026-12-17/README.md](measurements/2026-12-17/README.md) — [report] 2026-12-17 — Full-update timing over runs of 40 s and more, with GPU clock and power logs.
- [measurements/2026-12-17b/README.md](measurements/2026-12-17b/README.md) — [report] 2026-12-17 — Cost of rebuilding bond addresses per update (tag dictionary, mutuality check, resolve), and of the re-sort with and without bonds; Nsight Compute logs.
- [grid_size_benchmark.md](grid_size_benchmark.md) — [report] — Throughput sweep over 6×6, 5×5 and 4×4 chunk grids per domain, benzene and water.
- [tracked_molecules_baseline.md](tracked_molecules_baseline.md) — [report] 2026-07-09 — Nsight Compute baseline and final result for the molecules-prep performance gate of the tracked-molecules package.

## Substances, long-range fields and reactions

The requirements behind these three plans are in `scenarios_group3_engine_requirements.md`, listed under "Scenario programme and feature requirements".

- [f10_substances_api_plan.md](f10_substances_api_plan.md) — [plan] 2026-07-04 — Runtime-defined substances: API contract, catalog schema v2, validation without creating a world.
- [field_module_plan.md](field_module_plan.md) — [plan] 2026-07-04 — Self-gravity and Coulomb as a separate pipeline: exact pair zone, chunk-grid convolution, domain-centre far field.
- [f13_reactions_plan.md](f13_reactions_plan.md) — [plan] 2026-07-04 — Reactions A+B ⇄ C declared as data: fusion and fission rules, one event executor.
- [collision_pipeline_plan.md](collision_pipeline_plan.md) — [plan] 2026-07-09 — Collision pipeline v2: reaction candidates from Verlet contacts, decision before the loop, commit in the tail.

## Energy accounting

- [energy_buffers_design.md](energy_buffers_design.md) — [design] 2026-07-09 — Per-molecule internal-energy buffer: reaction heat released gradually, heat capacity, pairwise exchange, exact ledger.
- [energy_meter_design.md](energy_meter_design.md) — [design] 2026-07-15 — Per-domain energy meter: column taxonomy, potentials consistent with forces, reactions, balance boundaries.
- [energy_meter_plan.md](energy_meter_plan.md) — [plan] 2026-07-15 — Implementation ladder of the meter, v1 and v1.5 (gravity and Coulomb potentials); executed.
- [energy_e0_e5_worklog.md](energy_e0_e5_worklog.md) — [worklog] 2026-07-10 — Consolidated record of implementing the energy buffers, commits E0–E5, with gates and numbers.
- [energy_e3_e5_worklog.md](energy_e3_e5_worklog.md) — [worklog] 2026-07-10 — Original log of the autonomous E3–E5 run; its content is included in the consolidated worklog.
- [exchange_sync_frame_handoff.md](exchange_sync_frame_handoff.md) — [handoff] — Numerical heating from exchanging energy on half-step velocities; the "sync frame" fix and its measurements.
- [exchange_stale_leak_handoff.md](exchange_stale_leak_handoff.md) — [handoff] 2026-08-01 — Energy leak of the exchange kernels traced to a stale acceleration in the sync frame.
- [loop_rotation_plan.md](loop_rotation_plan.md) — [plan] 2026-08-05 — Narrow loop rotated so each update ends with a force pass; executed, removes that leak.
- [drift_hunt_handoff_3.md](drift_hunt_handoff_3.md) — [handoff] 2026-08-05 — Hunt for residual energy drift in bonded worlds: what is already fixed, what remains.
- [drift_hunt_handoff_4.md](drift_hunt_handoff_4.md) — [handoff] 2026-08-05 — Continuation: two separate drift sources identified; the high-ε tail traced to the bond-core wall.

## Bonds

The formula authority is `bond_physics_spec.md` in "Start here". The force scheme went through three versions in July 2026 (the original blend → variant Г → scheme Б′); the documents below are grouped accordingly.

### Current scheme and machinery

- [bond_links_design.md](bond_links_design.md) — [design] 2026-07-10 — Bond machinery: storage, lists, resolve, cadences, determinism; its force formulas are superseded by the spec.
- [bond_blend_latch_plan.md](bond_blend_latch_plan.md) — [plan] 2026-07-25 — Self-contained plan of the current force scheme Б′ (blend substitution with a latch).
- [bond_blend_latch_concept.md](bond_blend_latch_concept.md) — [design] 2026-07-25 — Derivation of scheme Б′, parameter constraints, register of decisions and rejected moves.
- [bond_blend_latch_worklog.md](bond_blend_latch_worklog.md) — [worklog] 2026-07-25 — What was done while implementing Б′: decisions, defects found, measurements.
- [bond_wall_retype_plan.md](bond_wall_retype_plan.md) — [plan] 2026-08-01 — Bond-core wall moved from ε_B to the pair's ε_wall; first step of the strength package.
- [bond_links_worklog.md](bond_links_worklog.md) — [worklog] 2026-07-16 — Implementation log from bond storage through variant Г, with the numbered key decisions (KD).

### Implementation packages, in order

- [bond_storage_plan.md](bond_storage_plan.md) — [plan] 2026-07-16 — Bond records kept alive through sort, transfer, paging and save/load; no formation or rupture yet.
- [bond_preparation_plan.md](bond_preparation_plan.md) — [plan] 2026-07-17 — Per-update resolve of stored bonds into window-space partner lists; executed.
- [bond_dynamics_plan.md](bond_dynamics_plan.md) — [plan] 2026-07-17 — Wall, WCA and melt-degree lists plus the rupture and formation rules, without force changes.
- [bond_catalog_v3_plan.md](bond_catalog_v3_plan.md) — [plan] 2026-07-20 — `substances.json` schema v3: bond cards, absolute melt windows, per-molecule heat capacity.

### Earlier force schemes (history)

- [bond_lj_coupling_concept.md](bond_lj_coupling_concept.md) — [design] 2026-07-21 — Discussion of how Lennard-Jones and bonds coexist; closed in favour of variant Г.
- [bond_variant_g_patch_plan.md](bond_variant_g_patch_plan.md) — [plan] 2026-07-21 — Variant Г: binary bonds with melting as events; later replaced by Б′.
- [fade_ledger_fix_plan.md](fade_ledger_fix_plan.md) — [plan] 2026-07-22 — Kept as the record of a dead end: the rejected fade ledger of variant Г.
- [bond_substitution_concept.md](bond_substitution_concept.md) — [design] 2026-07-22 — Concept R1′ (bonded pair excluded from Lennard-Jones); no implementation plan, arithmetic partly carried into Б′.

### Bonds and reactions

- [bond_reactions_plan.md](bond_reactions_plan.md) — [plan] 2026-07-28 — Part A: minimal patch letting bonds and reactions share a world; bonded molecules do not react.
- [bond_reactions_report.md](bond_reactions_report.md) — [report] 2026-07-28 — Executor's report on part A.
- [bond_inheritance_plan.md](bond_inheritance_plan.md) — [plan] 2026-07-28 — Part B: products inherit a reagent's bonds by in-place mutation, enabling chemistry of solids.
- [bond_inheritance_report.md](bond_inheritance_report.md) — [report] 2026-07-28 — Executor's step-by-step report on part B.

### Authoring bonded solids

- [solid_authoring_design.md](solid_authoring_design.md) — [design] 2026-07-28 — Creating and welding bonded solids: spawn batches born with bonds, weld zones, removal.
- [solid_authoring_plan.md](solid_authoring_plan.md) — [plan] 2026-07-28 — Implementation plan for solid authoring; executed in five steps.
- [solid_authoring_report.md](solid_authoring_report.md) — [report] 2026-07-28 — Executor's report with gates and the revisions made against the design.

## Mechanical bodies

- [mech_v2_design.md](mech_v2_design.md) — [design] 2026-07-27 — Generalised mech body: anchor mask, per-layer payloads, optional drive, aperture between layers.
- [mech_v2_plan.md](mech_v2_plan.md) — [plan] 2026-07-27 — Implementation plan for mech v2, checked against the code.
- [mech_v2_report.md](mech_v2_report.md) — [report] 2026-07-27 — Executor's running report on mech v2.
- [spark_plug_plan.md](spark_plug_plan.md) — [plan] 2026-11-06 — Spark as a runtime property of a mech body that tops up nearby energy buffers; implemented.
- [mech_objects_task.md](mech_objects_task.md) — [task brief] 2026-07-07 — Mech v1: tunnel, axis and pin as inter-layer objects; superseded by v2.
- [mech_objects_report.md](mech_objects_report.md) — [report] 2026-07-07 — Executor's report on mech v1: step statuses, findings, revisions.
- [mech_master_integration_task.md](mech_master_integration_task.md) — [task brief] — Merging the mech v1 branch into master after the determinism work.

## Mechanisms built in the simulation

- [chain_drive_passport.md](chain_drive_passport.md) — [passport] 2026-11-09 — Toothed chain drive that works on the stand: geometry, the chain sigma, code, open items.
- [pneumatic_engine_passport.md](pneumatic_engine_passport.md) — [passport] 2026-11-05 — Draft: single-acting pneumatic engine with a slide valve; layout, valve events, flow estimates.
- [steam_engine_worklog.md](steam_engine_worklog.md) — [worklog] 2026-11-05 — Autonomous steam-engine build: designs, every run with numbers, gear, belt and chain experiments.
- [ice_engine_worklog.md](ice_engine_worklog.md) — [worklog] 2026-07-28 — Diesel engine, stages Э0–Э3: client revision, jig, material and sealing, piston in a cylinder.
- [ice_intake_exhaust_design.md](ice_intake_exhaust_design.md) — [design] 2026-11-05 — Draft notes on intake and exhaust for the engine in the two-layer world; nothing built.
- [ice_intake_exhaust_brief.md](ice_intake_exhaust_brief.md) — [task brief] 2026-11-04 — Brief for the design session that produced those notes.
- [ice_materials_experiment_brief.md](ice_materials_experiment_brief.md) — [task brief] 2026-10-27 — Experiment brief: bond parameters for piston and housing materials that survive 100 revolutions.
- [piston_friction_stand_brief.md](piston_friction_stand_brief.md) — [task brief] 2026-11-02 — Stand brief: sliding friction and seizing of a long piston for three pitch ratios.
- [gears_refactoring_plan.md](gears_refactoring_plan.md) — [plan] 2026-08-08 — Refactoring the gears stand (`SimTests/scenarios/gears_test.cu`) with bit-exact output as the safety net.

[`sketches/`](sketches/) holds the Python generators and rendered PNG/SVG of mechanism sketches 20–22 (gear-driven valve, pump variants, rotary disc valve), and `sketches/gears/` with frame snapshots of gear-pair, belt and chain runs from the gears stand.

## Feed and sink zones

- [feed_sink_zones_plan.md](feed_sink_zones_plan.md) — [plan] 2026-11-09 — Zones that create and remove matter at run time; implemented, as-built deviations listed first.
- [feed_sink_zones_task.md](feed_sink_zones_task.md) — [task brief] 2026-11-10 — Brief for the feature: feed zones hold a concentration, sink zones remove matter.
- [zones_editor_furnace_report.md](zones_editor_furnace_report.md) — [report] 2026-11-10 — Zones in the ParticleCraft editor and the boiler blueprint: what exists, deviations, what is not verified.
- [zones_editor_furnace_task.md](zones_editor_furnace_task.md) — [task brief] 2026-11-10 — Brief for integrating zones into the editor and moving the furnace scene into a blueprint.

Thermostat zones, the thermo brush and the force hand are specified as feature F5 in `scenarios_group2_engine_requirements.md`, listed under "Scenario programme and feature requirements".

## Simulation–render decoupling and threading

The resolved design is `decouple_sim_render_design.md` in "Start here".

- [decouple_impl/thread_safety_audit.md](decouple_impl/thread_safety_audit.md) — [audit] 2026-07-02 — As built: threads, shared resources, GPU event bridges, wait-for graph, shutdown order.
- [decouple_impl/architecture.md](decouple_impl/architecture.md) — [design] — Class map and ownership tree of the decoupled system, with per-step "implemented" notes.
- [decouple_sim_render_decisions.md](decouple_sim_render_decisions.md) — [design] — Decision record: each decision with its rationale, the rejected alternative, pitfalls, staging.

Per-step specifications, in the order the steps were built:

- [decouple_impl/A_verlet_phase.md](decouple_impl/A_verlet_phase.md) — [spec] — Step A: Verlet-list build extracted into its own phase.
- [decouple_impl/M_back_domains_toggle.md](decouple_impl/M_back_domains_toggle.md) — [spec] — Step M: run-time choice between one and two layers.
- [decouple_impl/B_snapshot.md](decouple_impl/B_snapshot.md) — [spec] — Step B: the snapshot as the data channel from simulation to render.
- [decouple_impl/B3_render_flip.md](decouple_impl/B3_render_flip.md) — [spec] — Step B3: render reads the published snapshot; the old render path is removed.
- [decouple_impl/domain_set_controller.md](decouple_impl/domain_set_controller.md) — [spec] — Pre-D: domain-set controller; spawn and remove moved out of the physics engine.
- [decouple_impl/D1a_sim_stream.md](decouple_impl/D1a_sim_stream.md) — [spec] — Step D1a: all simulation GPU work on one dedicated CUDA stream.
- [decouple_impl/D1b_owner_thread.md](decouple_impl/D1b_owner_thread.md) — [spec] 2026-07-02 — Step D1b: owner thread, command inbox, Play/Pause/make_step API.
- [decouple_impl/D2_async_sync_to_gpu.md](decouple_impl/D2_async_sync_to_gpu.md) — [spec] 2026-07-02 — Step D2: asynchronous upload of the active-domain table, guarded by an event.
- [decouple_impl/D3_deferred_rebuild.md](decouple_impl/D3_deferred_rebuild.md) — [spec] 2026-07-02 — Step D3: deferred-load rebuild, so the simulation never waits on disk.
- [decouple_impl/D4_camera_hybrid.md](decouple_impl/D4_camera_hybrid.md) — [spec] 2026-07-02 — Step D4: render-side camera policy (fresh, clamp or hold) for smooth panning.
- [decouple_impl/D5_tempo.md](decouple_impl/D5_tempo.md) — [spec] 2026-07-02 — Step D5: speed limit and rate read-out; automatic pacing deferred.
- [decouple_impl/G1_graphics_split.md](decouple_impl/G1_graphics_split.md) — [spec] 2026-07-02 — Step G1: two-step init, simulation core first and graphics optional.
- [decouple_impl/gpu_driven_count_experiments.md](decouple_impl/gpu_driven_count_experiments.md) — [report] 2026-06-29 — Dropped attempts to remove the instance-count readback, and why each failed.

## Rendering

The current buffer contract is `render_buffers.md` in "Start here".

- [layer_display_plan.md](layer_display_plan.md) — [plan] 2026-10-22 — Three layer display modes (front, back, front over dimmed back); implemented.
- [bond_render_plan.md](bond_render_plan.md) — [plan] 2026-10-22 — Bonds drawn as line segments; then multiple bonds and strain colouring. Includes results.
- [bond_multiplicity_perf_problem.md](bond_multiplicity_perf_problem.md) — [report] 2026-10-23 — Self-contained account of the cost of bond multiplicity in the render gather; closed.
- [visual_architecture.md](visual_architecture.md) — [design] — The early render path (direct CUDA-to-D3D11 fill), since replaced by the snapshot channel.
- [visual_analysis.md](visual_analysis.md) — [audit] — Strengths and weaknesses of that early render path.
- [visual_migration_plan.md](visual_migration_plan.md) — [plan] — Migration to the compact 12-byte particle record with colour and size lookup tables.

## Client (ParticleCraft), editor and world documents

The editor concept documents (`editor_nodes_concept.md`, `world_editor_concept.md`) live in the ParticleCraft repository under `Docs/`.

- [editor_v1_blocks.md](editor_v1_blocks.md) — [plan] 2026-10-24 — Scope and blocks of the first blueprint editor: molecules, bonds, mech bodies, gas regions, launch.
- [editor_v1_task_brief.md](editor_v1_task_brief.md) — [task brief] 2026-10-24 — Agent brief for building editor v1 as one task.
- [editor_v1_design.md](editor_v1_design.md) — [design] 2026-10-24 — Executor's design note: code layout and the rulings that shaped it.
- [editor_v1_report.md](editor_v1_report.md) — [report] 2026-10-24 — Findings, deviations and workarounds recorded while building editor v1.
- [editor_v1_progress.md](editor_v1_progress.md) — [worklog] 2026-10-24 — Item-by-item progress file of the same task.
- [world_document_schema.md](world_document_schema.md) — [spec] 2026-09-14 — Draft v2 of the world-document contract between the C# editor and the library.
- [substances_editor_brief.md](substances_editor_brief.md) — [task brief] 2026-09-14 — Brief for the substances (atoms and molecules) catalog editor.
- [unity-client-plan.md](unity-client-plan.md) — [plan] — From test stand to minimal application: menu, new/load, pause, save slots.
- [particlecraft_code_review_2026-07.md](particlecraft_code_review_2026-07.md) — [audit] 2026-07-03 — Code and architecture review of the Unity client, findings by priority.
- [autonomy_readiness_audit.md](autonomy_readiness_audit.md) — [audit] 2026-10-22 — Whether coding agents can verify their own work: library yes, Unity client not yet.

## Scenario programme and feature requirements

- [scenarios_group1_plan.md](scenarios_group1_plan.md) — [plan] 2026-07-03 — Launch scenarios, group 1: scene forge, boundary bands, site limit 8→16, scenario list.
- [scenarios_group2_engine_requirements.md](scenarios_group2_engine_requirements.md) — [spec] — Requirements F4–F7: velocity colouring, runtime gravity, thermostat zones, thermo brush, force hand.
- [scenarios_group2_plan.md](scenarios_group2_plan.md) — [plan] 2026-07-04 — Implementation plan for F6, F4 and F5, built on verified engine facts.
- [scenarios_group3_engine_requirements.md](scenarios_group3_engine_requirements.md) — [spec] — Requirements F10–F13: runtime substances, self-gravity, electric charges, reactions.

## Portability

- [webgpu_portability_audit.md](webgpu_portability_audit.md) — [audit] 2026-10-22 — Read-only audit of the CUDA code against WebGPU/WGSL limits.
- [webgpu_migration_plan.md](webgpu_migration_plan.md) — [plan] 2026-10-22 — Draft pilot plan for a WebGPU port; not signed off.
- [linux-graphics-compatibility.md](linux-graphics-compatibility.md) — [plan] 2026-06-18 — Linux render-interop plan; shelved, with the reason recorded.

## Code reviews, refactoring and known issues

- [code_review_2026-07.md](code_review_2026-07.md) — [audit] 2026-07-02 — Full code and architecture review in eight tracks, done before the refactoring pass.
- [refactoring_plan.md](refactoring_plan.md) — [plan] 2026-07-03 — Action plan derived from that review, in blocks with their status.
- [deferred_physics_fixes.md](deferred_physics_fixes.md) — [report] 2026-07-03 — Known issues deliberately left unfixed: analysis, approved fix shapes, conditions to reopen.
- [architecture-review.md](architecture-review.md) — [audit] — Architecture review against GROMACS and LAMMPS: duplication, data-flow and encapsulation findings.

## Conventions

**People and roles.** "Owner" is the project author, who makes the decisions; "executor" or "implementer" is the coding-agent session carrying out a brief; "architect", "producer" and "planning session" are sessions that prepared a design or a brief. "Поехали" ("go") is the owner's command that closes the question window and starts autonomous work.

**Testing words.** A "stand" is a scenario of the `SimTests` executable (for example `SimTests.exe gears`); "smoke" is its aggregated smoke set; a "gate" is a check that must be green before the next step; "goldens" are stored reference outputs compared bit for bit. A "passport" is a summary sheet of a mechanism or material with its measured numbers. "ncu" and "nsys" are NVIDIA Nsight Compute and Nsight Systems.

**Stage and step names** are local to a work package, and the same letter can mean different things: E0–E5 are the commits of the energy-buffer package; Э0–Э9 (Cyrillic Э) are the stages of the engine build; P0, D0–D3 and G are phases of the determinism plan, while A, M, B, D1a–D5 and G1 are steps of the render decoupling; 4A and 4B are the two parts of the phase restructure; F4–F13 are engine features of the scenario programme; K0–K2, X1/X2 and E2′/E3 are kernels of the collision, exchange and tail pipeline. Variant Г, concept R1′ and scheme Б′ are successive bond force schemes; KD-n, О-n and Д-n number decisions inside the bond documents.

**References that lead nowhere.** IDs such as D-022 or D-027 point to a decision log that is not published, and a few documents cite a roadmap, agent "memory" notes (for example `project_gears.md`) or the owner's own physics note (`Bond_связи_2.md`), which are not in this repository either. Absolute Windows paths refer to the author's machine.
