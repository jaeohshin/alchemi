#!/usr/bin/env bash
#
# Build GROMACS 2025.6. Every site-specific choice is an environment variable,
# because this now has to produce more than one binary:
#
#   desktop   sm_89 (RTX 4090), AVX_512 (Zen 5)          <- the defaults below
#   ada       sm_89 (RTX 4090), AVX2_256 (EPYC 7543)
#   syntax    sm_86 (A10/A40),  AVX2_256 (EPYC 7543)
#
# The defaults are the desktop's, unchanged, so running this bare still does
# what it always did.
#
# A binary built for ONE architecture cannot run on another. PTX is
# forward-compatible only, so an sm_89 build has no path down to the A10's
# sm_86: GROMACS reports the GPU as "non-functional" and aborts. That is
# measured, not assumed -- see notes/03_protocol_and_principles.md. Hence GMX_ARCH, and hence the
# multi-architecture build below, which carries a cubin per listed target and
# picks the right one at run time with no performance cost.
#
# Known architectures in reach of this project:
#   75  Turing      ada-004's RTX 6000 (6 GPUs, currently excluded by 09h)
#   80  Ampere      syntax a100
#   86  Ampere      syntax a10 (36 GPUs), a40 (21 GPUs)
#   89  Ada         desktop RTX 4090, ada-[001-003] RTX 4090 (16 GPUs)
#   90  Hopper      syntax h100, h200
#
# Examples:
#   # the desktop, as before
#   scripts/00b_build_gmx_2025_6.sh
#
#   # one binary for every GPU this project can reach, on an EPYC host
#   GMX_ARCH="75;80;86;89;90" GMX_SIMD=AVX2_256 \
#   GMX_PREFIX_SUFFIX=-multi BUILD_ROOT=/gpfs/jaeohshin/work/gmx_build \
#   CMAKE_BIN=~/miniforge3/envs/fm/bin/cmake CUDA_ROOT=/usr/local/cuda \
#   scripts/00b_build_gmx_2025_6.sh
#
# A suffixed prefix is deliberate: the sm_89 build at .local/gromacs-2025.6 is
# what ada's queued jobs point at through 09h, and replacing it underneath them
# would be reckless.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
GMX_ARCH="${GMX_ARCH:-89}"
GMX_SIMD="${GMX_SIMD:-AVX_512}"
GMX_PREFIX_SUFFIX="${GMX_PREFIX_SUFFIX:-}"
INSTALL_PREFIX="${INSTALL_PREFIX:-${ROOT_DIR}/.local/gromacs-2025.6${GMX_PREFIX_SUFFIX}}"
BUILD_ROOT="${BUILD_ROOT:-/tmp}"
TARBALL="${BUILD_ROOT}/gromacs-2025.tar.gz"
SRC_DIR="${BUILD_ROOT}/gmx2025_src"
BUILD_DIR="${BUILD_ROOT}/gmx2025_build${GMX_PREFIX_SUFFIX}"
CMAKE_BIN="${CMAKE_BIN:-/home/jaeohshin/miniconda3/envs/gro/bin/cmake}"
CUDA_ROOT="${CUDA_ROOT:-/usr/local/cuda-12.9}"
MAKE_JOBS="${MAKE_JOBS:-16}"

echo "=== building GROMACS 2025.6"
echo "    arch   : ${GMX_ARCH}"
echo "    simd   : ${GMX_SIMD}"
echo "    prefix : ${INSTALL_PREFIX}"
echo "    cuda   : ${CUDA_ROOT}  ($(${CUDA_ROOT}/bin/nvcc --version 2>/dev/null | grep -o 'release [0-9.]*' || echo 'no nvcc'))"
echo "    cmake  : ${CMAKE_BIN}"
echo "    jobs   : ${MAKE_JOBS}"

mkdir -p "${BUILD_ROOT}"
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
  -DCMAKE_CUDA_ARCHITECTURES="${GMX_ARCH}" \
  -DGMX_CUDA_TARGET_SM="${GMX_ARCH}" \
  -DGMX_SIMD="${GMX_SIMD}" \
  -DGMX_MPI=OFF \
  -DGMX_OPENMP=ON

make -j "${MAKE_JOBS}"
make install

echo "=== Installed GROMACS 2025.6 at ${INSTALL_PREFIX}"
"${INSTALL_PREFIX}/bin/gmx" --version | head -n 25

# Prove the binary actually carries the architectures it was asked for. A
# silent arch mismatch is the failure this script exists to prevent, and it
# does not show up until a job lands on the wrong node.
for lib in "${INSTALL_PREFIX}"/lib64/libgromacs.so "${INSTALL_PREFIX}"/lib/libgromacs.so; do
  if [[ -e "${lib}" ]] && command -v cuobjdump >/dev/null; then
    echo "=== cubins in $(basename "${lib}")"
    cuobjdump --list-elf "${lib}" 2>/dev/null \
      | grep -o 'sm_[0-9]*' | sort -u | tr '\n' ' '
    echo
    break
  fi
done
