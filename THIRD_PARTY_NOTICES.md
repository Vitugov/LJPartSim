# Third-party code

LJPartSim itself is under the MIT License (see [LICENSE](LICENSE)). The repository also
carries or references the following third-party code, each under its own license.

| Component | Where | License | License text |
|---|---|---|---|
| [nlohmann/json](https://github.com/nlohmann/json) | `external/nlohmann_json` (git submodule) | MIT | `external/nlohmann_json/LICENSE.MIT` |
| [spdlog](https://github.com/gabime/spdlog) 1.17.0 | `external/spdlog` (vendored files) | MIT | `external/spdlog/LICENSE` |
| [{fmt}](https://github.com/fmtlib/fmt) | bundled inside spdlog (`external/spdlog/include/spdlog/fmt/bundled`) | MIT | in the bundled sources |
| [LZ4](https://github.com/lz4/lz4) | `external/lz4/lz4.c`, `external/lz4/lz4.h` | BSD 2-Clause | at the top of both files |

Local changes to third-party code: the bundled {fmt} carries a small patch that lets it
compile under nvcc (CUDA 13); it is described in `external/spdlog_fmt_cuda13_patch.txt`.

Build-time dependencies that are not part of this repository: the NVIDIA CUDA Toolkit
and the Microsoft Visual C++ toolchain, each under its vendor's license.
