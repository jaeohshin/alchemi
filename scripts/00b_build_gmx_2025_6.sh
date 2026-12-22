#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
INSTALL_PREFIX="${ROOT_DIR}/.local/gromacs-2025.6"
TARBALL="/tmp/gromacs-2025.tar.gz"
SRC_DIR="/tmp/gmx2025_src"
BUILD_DIR="/tmp/gmx2025_build"
CMAKE_BIN="${CMAKE_BIN:-/home/jaeohshin/miniconda3/envs/gro/bin/cmake}"
CUDA_ROOT="${CUDA_ROOT:-/usr/local/cuda-12.9}"

if [[ ! -f "${TARBALL}" ]]; then
  curl -fSL https://ftp.gromacs.org/gromacs/gromacs-2025.6.tar.gz -o "${TARBALL}"
fi

if [[ ! -f "${SRC_DIR}/CMakeLists.txt" ]]; then
  mkdir -p "${SRC_DIR}"
  tar -xzf "${TARBALL}" -C "${SRC_DIR}" --strip-components=1
fi

rm -rf "${BUILD_DIR}"
mkdir -p "${BUILD_DIR}"
cd "${BUILD_DIR}"

export PATH="${CUDA_ROOT}/bin:${PATH}"

"${CMAKE_BIN}" "${SRC_DIR}" \
  -DCMAKE_INSTALL_PREFIX="${INSTALL_PREFIX}" \
  -DCMAKE_BUILD_TYPE=Release \
  -DGMX_BUILD_OWN_FFTW=ON \
  -DGMX_GPU=CUDA \
  -DCUDAToolkit_ROOT="${CUDA_ROOT}" \
  -DCMAKE_CUDA_COMPILER="${CUDA_ROOT}/bin/nvcc" \
  -DCMAKE_CUDA_ARCHITECTURES=89 \
  -DGMX_CUDA_TARGET_SM=89 \
  -DGMX_SIMD=AVX_512 \
  -DGMX_MPI=OFF \
  -DGMX_OPENMP=ON

make -j 16
make install

echo "=== Installed GROMACS 2025.6 ==="
"${INSTALL_PREFIX}/bin/gmx" --version | head -n 25
