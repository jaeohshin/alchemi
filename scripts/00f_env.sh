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
# notes/03_protocol_and_principles.md requires both sites to run identical
# software, and the commonest way to break that is to pick up a different
# toolchain by accident. On ada in particular, the user's shell init puts
# /usr/local/cuda (CUDA 13.2) ahead of everything, so a bare `module load
# cuda/12.9.1` leaves `which nvcc` pointing at the wrong version.

ALCHEMI_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export ALCHEMI_ROOT
export ALCHEMI_ENV="${ALCHEMI_ROOT}/.local/alchemi_env"

# Three sites, two of which share /gpfs and therefore share this checkout.
# The site is decided by the filesystem first and the hostname second, because
# the filesystem is what determines which builds are reachable and whether two
# workers can see each other's locks. Until syntax existed this test was
# "has modules and /opt/ohpc/pub/cuda" -- which syntax also satisfies, so it
# would have called itself ada and reached for a build that cannot run there.
case "${ALCHEMI_ROOT}" in
  /gpfs/*)
    module load cuda/12.9.1 2>/dev/null || true
    export ALCHEMI_CUDA=/opt/ohpc/pub/cuda/12.9.1
    case "$(hostname -s)" in
        syn*)  export ALCHEMI_SITE=syntax ;;
        ada*)  export ALCHEMI_SITE=ada ;;
        *)     export ALCHEMI_SITE=gpfs ;;
    esac
    # Both gpfs sites use the multi-arch build, not just syntax. syntax has no
    # sm_89 card so it has no choice, but ada taking the same build is a
    # decision: it makes the two sites bit-for-bit the same software, which
    # Principle 3 asks for and which the sm_89-only build cannot give. Safe to
    # do because it was measured, not assumed -- the two builds return
    # identical single-point energies on all 11 terms (see the commit that
    # added provenance to 09b). The sm_89 build is left in place, unused.
    export ALCHEMI_GMX="${ALCHEMI_ROOT}/.local/gromacs-2025.6-multi"
    ;;
  *)
    export ALCHEMI_CUDA=/usr/local/cuda-12.9
    export ALCHEMI_SITE=desktop
    # The desktop is Zen 5 and its build is AVX_512; the gpfs builds are
    # AVX2_256 for EPYC 7543. These are not interchangeable in either
    # direction, which is why GROMACS is never synced between sites.
    export ALCHEMI_GMX="${ALCHEMI_ROOT}/.local/gromacs-2025.6"
    ;;
esac

# The pool a worker belongs to: whose locks it can see. Two workers with the
# same pool are kept apart by the per-run mkdir lock -- measured on gpfs at
# 200 races between ada and syntax, exactly one winner every time, and the
# loser able to read the winner's owner.json in all 200. Two workers in
# DIFFERENT pools cannot see each other at all, and nothing but the work split
# keeps them off the same run.
case "${ALCHEMI_ROOT}" in
  /gpfs/*) export ALCHEMI_POOL=gpfs ;;
  *)       export ALCHEMI_POOL=desktop ;;
esac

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
