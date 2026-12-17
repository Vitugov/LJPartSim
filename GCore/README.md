# GCore — generic GPU/host utilities (header-only)

The bottom layer of the solution: `GCore ← InfiniteGpuWorld ← Sim`. No build
output — an include directory (`gcore/*.h`, namespace `gcore`) with a Utility
project for IDE visibility. Neither `InfiniteGpuWorld` nor `Sim` directories
are ever on GCore's include path: a reverse dependency is a compile error.

## Admission rules — ALL of these, no exceptions by interpretation

1. **Used by BOTH `InfiniteGpuWorld` and `Sim` today** (not "might be useful").
2. **Zero reverse dependencies**: GCore knows nothing about domains, paging,
   simulation, rendering or the DLL boundary.
3. **Zero domain semantics**: pure GPU/host utilities only.

**NOTHING "for future use".** A utility that only one project uses lives in
that project until a second consumer actually appears.

### Family exceptions — granted by ENUMERATION only

An exception is a visible edit to this list, never an interpretation of a rule:

- **GPU-container family**: `d_array`, `h_array`, `d_pointer`,
  `pinned_buffer_pool` — admitted as a unit alongside `cuda_utils`
  (the family's core is used by both projects; splitting the family across
  projects would be worse than the rule).

## Contents

| Header | What |
|---|---|
| `cuda_error_check.h` | `CHECK_CUDA_ERROR` / `_NOTHROW` macros + `gcore::CudaError` |
| `cuda_utils.h` | inline alloc/copy/stream/event helpers (`gcore::cuda_utils`) |
| `d_array.h` / `h_array.h` / `d_pointer.h` | owning GPU / pinned-host containers |
| `pinned_buffer_pool.h` | thread-safe pool of pinned transfer buffers |
| `math_utils.h` | `floor_div` / `floor_mod` |
| `int2_hash.h` | `Int2Hash` / `Int2Equal` |
| `log_macro.h` + `log_session.h` + `logger_factory.h` + `logger_config.h` | host logging facade (`gcore::log`, spdlog-backed; header-only). On publication of InfiniteGpuWorld the macro definition point here swaps to a sink/callback without touching consumer call sites. |
