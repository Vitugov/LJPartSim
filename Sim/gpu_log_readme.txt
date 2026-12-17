GPU Log System — README
=======================

A lightweight event log for CUDA kernels: kernels push fixed-size POD records
(32 bytes: code + tick + packed block/thread + four uint32 fields a..d) into a
device ring buffer; the host snapshots and formats them into the CPU log
(spdlog) once per frame.

Key properties
- POD records, no strings on the device; drop-new policy on overflow.
- Own CUDA stream for the flush copies; reads are event-ordered against the
  sim stream (set_ordering_stream, injected by the initializer) — no global
  sync on the hot path.
- RAII host wrapper (GpuLogSession); flush on destruction.
- Compile-time switch PC_GPU_LOG_ENABLED (core/configs/gpu_log_config_flags.h).
  NOTE: the log is ENABLED in Release too — push is only reached on the error
  path of the bound guards, so it costs nothing while the sim is healthy, yet
  field diagnostics survive into production. Set the flag to 0 for a true
  zero-cost build (the descriptor becomes an empty stub, calls compile away);
  the protective bound CHECKS themselves do not depend on the flag.

Files (Sim/core/log/)
  gpu_log_entry.h      POD record + the GpuLogCode enum (the real code list:
                       CAP_OVERFLOW_* / VERLET_* / NULL_SRC_DOMAIN_* / STALE_* /
                       LBS_* / MOL_LEAVE_NO_RECEIVER / ... — see the header,
                       every code documents its a..d payload inline)
  gpu_log_desc.cuh     device descriptor: push_fields / push_warp0_fields / push
  gpu_log_session.h/cu host RAII wrapper: get_descriptor(tick), flush_if_needed,
                       set_ordering_stream
  gpu_log_settings.h   runtime settings struct (capacity; default 256K records)
  ../configs/gpu_log_config_flags.h  compile-time PC_GPU_LOG_ENABLED

Lifecycle (see SimulationInitializer for the real wiring)
1. Create LogSession (CPU log) FIRST, GpuLogSession second — the GPU log
   flushes into the CPU log on destruction, so it must die first. Declaration
   order in the owner does this via RAII.
2. Initializer injects the sim stream: gpu_log->set_ordering_stream(sim_stream).
3. Per update: desc = gpu_log->get_descriptor(tick) goes into KernelDataSet;
   flush_if_needed() runs at the end of the update.

In kernels
  data.gpu_log.push_fields(CODE, a, b, c, d);          // any thread
  data.gpu_log.push_warp0_fields(CODE, a, b, c, d);    // lane 0 only (~32x fewer)
Prefer pushing ONLY on error paths guarded by bound checks (the codebase
convention: guards always run, logging is the diagnosis, not the protection).

Output format
  [GPU][tick=123][CAP_OVERFLOW_DOM_LJ][b=(17,0),t=(3,0)] a=42, b=100, c=5, d=0
On overflow the flush reports written/capacity/dropped counts; remedies:
warp0 pushes, higher capacity in the settings, or fewer codes.
