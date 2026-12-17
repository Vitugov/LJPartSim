cmake_minimum_required(VERSION 3.24)
project(ljpartsim_bench LANGUAGES C CXX CUDA)

# Repo root (this file lives in <root>/linux_build)
set(ROOT ${CMAKE_CURRENT_SOURCE_DIR}/..)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CUDA_STANDARD 20)
set(CMAKE_CUDA_STANDARD_REQUIRED ON)

# Match the Windows build (sm_80 SASS + compute_80 PTX -> JIT to the 4080's sm_89 at runtime).
# Override with -DCMAKE_CUDA_ARCHITECTURES=89 for a native build.
if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
  set(CMAKE_CUDA_ARCHITECTURES "80-real;80-virtual")
endif()

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# MSVC pulls these in transitively; gcc/nvcc do not. Force-include them into every
# C++/CUDA translation unit so we don't have to touch ~dozens of headers. (Not applied
# to C — lz4.c brings its own.)
set(FORCE_INC " -include cstdint -include cstddef -include cstring -include cstdio -include cstdlib -include cmath")
string(APPEND CMAKE_CUDA_FLAGS "${FORCE_INC}")
string(APPEND CMAKE_CXX_FLAGS  "${FORCE_INC}")

# Exact compiled-source list mirrored from Sim/Sim.vcxproj (NOT a glob — the Sim
# directory contains orphan .cu files not part of the real build, e.g. dead
# diagnostics that include since-deleted headers).
set(SIM_CPP_SRCS
  logger_factory.cpp log_session.cpp runtime_settings.cpp sim_api.cpp
  strategy_parameters_factory.cpp
)
set(SIM_CU_SRCS
  active_domains_index.cu camera_controller.cu gpu_log_session.cu neighbors_manager.cu
  domains_index.cu domains_update_calculator.cu domain_initializer.cu spatial_page_manager.cu
  serialize_manager.cu cache_manager.cu save_load_manager.cu storage_controller.cu
  domain_working_set.cu Sim.cu simulation_controller.cu simulation_initializer.cu
  uniform_fill_strategy.cu uniform_domain_particle_filler.cu flow_fill_strategy.cu
  flow_fill_domain_particle_filler.cu visual_common_data_preparer.cu visual_pipeline.cu
  world_simulation_manager.cu window_index.cuh
)
list(TRANSFORM SIM_CPP_SRCS PREPEND ${ROOT}/Sim/)
list(TRANSFORM SIM_CU_SRCS  PREPEND ${ROOT}/Sim/)

add_executable(simtests_linux
  ${SIM_CPP_SRCS}
  ${SIM_CU_SRCS}
  ${ROOT}/external/lz4/lz4.c
  ${ROOT}/SimTests/kernel.cu
)

# window_index.cuh is a compiled CUDA translation unit (CudaCompile in the vcxproj).
set_source_files_properties(${ROOT}/Sim/window_index.cuh PROPERTIES LANGUAGE CUDA)

set_target_properties(simtests_linux PROPERTIES
  CUDA_SEPARABLE_COMPILATION ON
)

target_include_directories(simtests_linux PRIVATE
  ${ROOT}/Sim
  ${ROOT}/Sim/SharedDefs
  ${ROOT}/external/lz4
  ${ROOT}/external/spdlog/include
)

# Cross-platform defines from the Windows build (no NVTX, no D3D11 on Linux).
target_compile_definitions(simtests_linux PRIVATE
  FMT_UNICODE=0
  SPDLOG_DISABLE_DEFAULT_LOGGER
  SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_INFO
)

target_compile_options(simtests_linux PRIVATE
  $<$<COMPILE_LANGUAGE:CUDA>:--use_fast_math>
  $<$<COMPILE_LANGUAGE:CUDA>:-O3>
)
