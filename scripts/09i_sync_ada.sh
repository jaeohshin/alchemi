#!/usr/bin/env bash
#
# Move work between this desktop and the ada cluster (ada.kias.re.kr).
#
#   scripts/09i_sync_ada.sh push     # send code and inputs to ada
#   scripts/09i_sync_ada.sh pull     # bring per-edge verdicts back
#   scripts/09i_sync_ada.sh status   # what ada holds, and its queue
#
# The two machines share no filesystem, so inputs go up and verdicts come down.
# What does NOT travel: trajectories, tpr files and per-switch logs. They are
# ~0.5 GB per edge-leg and are only needed where the run happens. /gpfs has 49 TB
# so they can simply stay there; only the ~20 KB of verdicts per edge is worth
# copying back, and that is what the README status block is built from.
#
# GROMACS is NOT synced: ada is an EPYC 7543 (Zen 3, no AVX-512) and the desktop
# build targets Zen 5 AVX_512, so the binary would fault. ada has its own build
# under .local/ on the remote side, which push leaves alone.
set -euo pipefail

HOST="${ADA_HOST:-ada-jaeohshin}"
REMOTE="/gpfs/jaeohshin/work/alchemi"
LOCAL="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$LOCAL"

case "${1:-}" in
push)
    echo "== pushing code and inputs to ${HOST}:${REMOTE}"
    ssh "$HOST" "mkdir -p ${REMOTE}/logs"
    # Only the listed directories are sent, so the remote .local/ -- the ada
    # GROMACS build and python env -- is never touched. No --delete anywhere:
    # the remote holds run output this script must not remove.
    DIRS=(scripts configs data/prepared outputs/network outputs/ligands_param)
    # rsync will not create a nested destination path on its own (--mkpath is not
    # in every build), so make the parents first in one round trip.
    ssh "$HOST" "mkdir -p $(printf "${REMOTE}/%s " "${DIRS[@]}")"
    for d in "${DIRS[@]}"; do
        [[ -e "$d" ]] || { echo "   missing locally, skipped: $d"; continue; }
        echo "   $d"
        rsync -az --info=stats1 --exclude='__pycache__' \
            "$d/" "$HOST:$REMOTE/$d/"
    done
    echo "== done. Remote tree:"
    ssh "$HOST" "du -sh ${REMOTE}/* 2>/dev/null | sort -k2"
    ;;
pull)
    echo "== pulling per-edge verdicts from ${HOST}"
    mkdir -p outputs/pmx_runs
    # only the small files; see the note at the top
    rsync -az --info=stats1 \
        --include='*/' \
        --include='edge_summary.json' \
        --include='results.txt' \
        --include='calibration.json' \
        --exclude='*' \
        "$HOST:$REMOTE/outputs/pmx_runs/" outputs/pmx_runs/
    echo "== refreshing the README status block"
    .local/alchemi_env/bin/python scripts/10_status.py
    ;;
status)
    echo "== remote tree"
    ssh "$HOST" "du -sh ${REMOTE}/* 2>/dev/null | sort -k2; echo; \
        echo '-- finished edges:'; \
        ls ${REMOTE}/outputs/pmx_runs/*/*/edge_summary.json 2>/dev/null | wc -l; \
        echo '-- my jobs:'; squeue -u \$USER; \
        echo '-- GPUs free:'; sinfo -N -o '%N %T %G %C' -h"
    ;;
*)
    sed -n '2,20p' "$0"
    exit 2
    ;;
esac
