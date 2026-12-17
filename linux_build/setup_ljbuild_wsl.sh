#!/usr/bin/env bash
# ============================================================================
# Reproduce the WSL2 Linux build toolchain for LJPartSim (simtests_linux).
#
# The toolchain is CONDA-based (miniforge), NOT system apt — this is why
# `nvcc`/`gcc`/`cmake` are not on PATH and `/usr/local/cuda` is empty until you
# `conda activate ljbuild`. Mirrors the 2026-06-16 setup:
#   conda env "ljbuild": cuda-toolkit 12.9, gcc/g++ (conda gxx ~14.3), cmake, make.
#
# Run inside WSL2 Ubuntu (idempotent — skips steps already done):
#   wsl bash /mnt/c/<path-to>/LJPartSim/linux_build/setup_ljbuild_wsl.sh
#
# If the env already exists, you do NOT need this — just:
#   source ~/miniforge3/etc/profile.d/conda.sh && conda activate ljbuild
#   export PATH="$CONDA_PREFIX/nvvm/bin:$PATH"
#   cmake --build ~/ljbuild_out -j $(nproc)
# ============================================================================
set -e

MINIFORGE="$HOME/miniforge3"
ENV_NAME="ljbuild"
BUILD_OUT="$HOME/ljbuild_out"
# Repo root = parent of this script's directory (works from /mnt/c or a clone).
REPO="$(cd "$(dirname "$0")/.." && pwd)"

# 1. Miniforge (conda/mamba) -------------------------------------------------
if [ ! -d "$MINIFORGE" ]; then
  echo "=== installing Miniforge ==="
  cd "$HOME"
  wget -q https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh -O miniforge.sh
  bash miniforge.sh -b -p "$MINIFORGE"
fi

# 2. Build environment -------------------------------------------------------
source "$MINIFORGE/etc/profile.d/conda.sh"
if [ ! -d "$MINIFORGE/envs/$ENV_NAME" ]; then
  echo "=== creating conda env '$ENV_NAME' (cuda-toolkit 12.9 + gcc/g++ + cmake) ==="
  "$MINIFORGE/bin/mamba" create -y -n "$ENV_NAME" -c conda-forge cuda-toolkit=12.9 cmake make gxx gcc
fi

# 3. Configure + build -------------------------------------------------------
conda activate "$ENV_NAME"
# cicc lives in $CONDA_PREFIX/nvvm/bin and is NOT on PATH by default — nvcc needs it.
export PATH="$CONDA_PREFIX/nvvm/bin:$PATH"

echo "=== toolchain ==="
nvcc --version | tail -1
cmake --version | head -1

echo "=== configure ==="
cmake -S "$REPO/linux_build" -B "$BUILD_OUT" -DCMAKE_BUILD_TYPE=Release

echo "=== build ==="
cmake --build "$BUILD_OUT" -j "$(nproc)"

echo "=== done: $BUILD_OUT/simtests_linux ==="
ls -la "$BUILD_OUT/simtests_linux"
