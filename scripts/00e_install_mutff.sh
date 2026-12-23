#!/usr/bin/env bash
# 00e — Install pmx's mutation force fields into this site's GROMACS.
#
# The hybrid topologies 09a writes begin with
#
#     #include "amber14sbmut.ff/forcefield.itp"
#
# and grompp resolves that against the GROMACS share/gromacs/top directory.
# pmx ships the directory inside its own package data, but installing pmx does
# not put it where grompp looks, so a freshly built GROMACS cannot read a
# single topology this project produces. On the desktop that copy was made by
# hand during setup, which is exactly why ada ran 32 edges straight into
#
#     Fatal error: Topology include file "amber14sbmut.ff/forcefield.itp" not found
#
# before anything had computed a single step. A setup step that lives only in
# someone's shell history is a setup step the second site does not have.
#
# Run after building GROMACS and after any pmx reinstall:
#
#   scripts/00e_install_mutff.sh          # install what is missing
#   scripts/00e_install_mutff.sh --check  # verify, change nothing
#
# Idempotent: an identical copy is left alone, a differing one is replaced.
set -euo pipefail
cd "$(dirname "$0")/.."

ALCHEMI_QUIET=1 source scripts/00f_env.sh

# Both of the force fields the desktop carries. amber14sbmut is the one every
# topology includes; amber99sb-star-ildn-mut is kept only so the two sites hold
# the same set, since a difference nobody can explain is a difference nobody
# can rule out later.
FFS=(amber14sbmut.ff amber99sb-star-ildn-mut.ff)

SRC="$(${ALCHEMI_ENV}/bin/python -c 'import pmx, pathlib; print(pathlib.Path(pmx.__file__).parent / "data" / "mutff")')"
# Whichever GROMACS this site actually runs, not a fixed path: /gpfs now
# carries two builds and the force fields have to live in the one that is
# used, or grompp resolves the #include against a top dir without them.
DST="${ALCHEMI_GMX}/share/gromacs/top"

[[ -d "$SRC" ]] || { echo "pmx mutff not found at $SRC" >&2; exit 1; }
[[ -d "$DST" ]] || { echo "GROMACS top dir not found at $DST" >&2; exit 1; }

check_only=0
[[ "${1:-}" == "--check" ]] && check_only=1
rc=0

for ff in "${FFS[@]}"; do
    if [[ ! -d "$SRC/$ff" ]]; then
        echo "  MISSING IN PMX  $ff"; rc=1; continue
    fi
    if [[ -d "$DST/$ff" ]] && diff -rq "$SRC/$ff" "$DST/$ff" >/dev/null 2>&1; then
        echo "  ok              $ff"
        continue
    fi
    if (( check_only )); then
        echo "  NOT INSTALLED   $ff"; rc=1; continue
    fi
    rm -rf "${DST:?}/$ff"
    cp -r "$SRC/$ff" "$DST/$ff"
    diff -rq "$SRC/$ff" "$DST/$ff" >/dev/null
    echo "  installed       $ff"
done

echo "  top dir: $DST"
exit $rc
