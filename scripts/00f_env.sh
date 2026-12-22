#!/usr/bin/env bash
#
# Put this project's toolchain on PATH, on either site. Source it, do not run it:
#
#     source scripts/00f_env.sh
#
# Then `gmx`, `pmx` and `python` are this project's, and $ALCHEMI_* name the
# pieces. Idempotent, and safe inside a SLURM job script.
#
# Why a script rather than instructions: Principle 3 in
# notes/06_protocol_and_principles.md requires both sites to run identical
# software, and the commonest way to break that is to pick up a different
# toolchain by accident. On ada in particular, the user's shell init puts
# /usr/local/cuda (CUDA 13.2) ahead of everything, so a bare `module load
# cuda/12.9.1` leaves `which nvcc` pointing at the wrong version.

ALCHEMI_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export ALCHEMI_ROOT
export ALCHEMI_GMX="${ALCHEMI_ROOT}/.local/gromacs-2025.6"
export ALCHEMI_ENV="${ALCHEMI_ROOT}/.local/alchemi_env"

# ada is a cluster with modules and its own CUDA layout; the desktop is not.
if command -v module >/dev/null 2>&1 && [[ -d /opt/ohpc/pub/cuda/12.9.1 ]]; then
    module load cuda/12.9.1 2>/dev/null || true
    export ALCHEMI_CUDA=/opt/ohpc/pub/cuda/12.9.1
    export ALCHEMI_SITE=ada
else
    export ALCHEMI_CUDA=/usr/local/cuda-12.9
    export ALCHEMI_SITE=desktop
fi

case ":${PATH}:" in
    *":${ALCHEMI_GMX}/bin:"*) ;;
    *) export PATH="${ALCHEMI_GMX}/bin:${ALCHEMI_ENV}/bin:${PATH}" ;;
esac

alchemi_versions() {
    echo "site     : ${ALCHEMI_SITE}  (${ALCHEMI_ROOT})"
    echo "commit   : $(cd "$ALCHEMI_ROOT" && git rev-parse --short HEAD 2>/dev/null || echo '(not a git tree)')"
    "${ALCHEMI_GMX}/bin/gmx" --version 2>/dev/null \
        | grep -E "GROMACS version|SIMD instructions|CUDA runtime" | sed 's/^/           /'
    "${ALCHEMI_ENV}/bin/python" -c "import pmx,numpy,scipy,sys;print('           pmx %s  numpy %s  scipy %s  python %s'%(pmx.__version__,numpy.__version__,scipy.__version__,sys.version.split()[0]))" 2>/dev/null
}
export -f alchemi_versions 2>/dev/null || true

if [[ -z "${ALCHEMI_QUIET:-}" ]]; then
    alchemi_versions
fi
