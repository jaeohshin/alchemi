#!/usr/bin/env bash
#
# Move work between this desktop and the ada cluster (ada.kias.re.kr).
#
#   scripts/09i_sync_ada.sh push     # git push code and inputs to ada
#   scripts/09i_sync_ada.sh pull     # bring verdicts back (via 09q, guarded)
#   scripts/09i_sync_ada.sh status   # what ada holds, and its queue
#   scripts/09i_sync_ada.sh verify   # confirm both sites run identical software
#   scripts/09i_sync_ada.sh move-out A_052__A_052_q2 gaff2   # carry one edge over
#   scripts/09i_sync_ada.sh move-in  A_052__A_052_q2 gaff2   # bring it back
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
    # Code and inputs travel by git, not rsync: ada is a real git remote with
    # receive.denyCurrentBranch=updateInstead, so after a push its working tree
    # IS the pushed commit. That makes site parity checkable by commit sha
    # (Principle 3) instead of by trusting a file copy. Everything the runs need
    # is tracked -- scripts, configs, data/prepared, outputs/network (the 216
    # hybrids) and outputs/ligands_param -- so one push delivers all of it.
    #
    # GitHub cannot serve ada: the repository is private and ada has no
    # credentials for it. Pushing desktop -> ada over ssh needs none.
    if ! git -C "$LOCAL" remote get-url ada >/dev/null 2>&1; then
        echo "== adding the ada remote"
        git -C "$LOCAL" remote add ada "${HOST}:${REMOTE}"
    fi
    if [[ -n "$(git -C "$LOCAL" status --porcelain -- scripts configs data outputs/network outputs/ligands_param)" ]]; then
        echo "!! commit your changes to scripts/configs/inputs first -- a push only"
        echo "   carries commits, so uncommitted edits would leave the sites apart."
        git -C "$LOCAL" status --short -- scripts configs data outputs/network outputs/ligands_param
        exit 1
    fi
    echo "== pushing $(git -C "$LOCAL" rev-parse --short HEAD) to ${HOST}:${REMOTE}"
    git -C "$LOCAL" push ada main
    ssh "$HOST" "cd ${REMOTE} && command git log --oneline -1 && \
        echo \"   tracked files: \$(command git ls-files | wc -l)\" && \
        echo \"   working tree : \$(command git status --porcelain | grep -c '^ *[MADRU]') modified, \$(command git status --porcelain | grep -c '^??') untracked\""
    ;;
pull)
    # This used to rsync straight into outputs/pmx_runs. rsync resolves a
    # collision by mtime, so if two sites ever computed the same run -- a slip
    # in the work split, a deliberate cross-site check, a stray 09g in the
    # wrong terminal -- the newer file won and the other number was gone with
    # nothing printed. The analysis would then run on a silent mixture of two
    # sites, which is the one failure that cannot be found afterwards from the
    # files. 09q stages, compares and merges only what is missing; a run both
    # sites computed is reported with both numbers and left alone.
    .local/alchemi_env/bin/python scripts/09q_collect.py --apply "$@"
    rc=$?
    echo "== refreshing the README status block"
    .local/alchemi_env/bin/python scripts/10_status.py
    exit $rc
    ;;
status)
    echo "== remote tree"
    ssh "$HOST" "du -sh ${REMOTE}/* 2>/dev/null | sort -k2; echo; \
        echo '-- finished edges:'; \
        ls ${REMOTE}/outputs/pmx_runs/*/*/edge_summary.json 2>/dev/null | wc -l; \
        echo '-- my jobs:'; squeue -u \$USER; \
        echo '-- GPUs free:'; sinfo -N -o '%N %T %G %C' -h"
    ;;
verify)
    # Principle 3: the two sites must run identical software. pip's version
    # string is not the identity -- pmx's versioneer reports "2.1" without git
    # metadata and a git-describe string with it, for the same code -- so this
    # compares what actually determines results.
    echo "== local"
    .local/gromacs-2025.6/bin/gmx --version 2>/dev/null \
        | grep -E "GROMACS version|SIMD instructions|CUDA runtime" | sed 's/^/   /'
    .local/alchemi_env/bin/python -c "import pmx,numpy,scipy,sys; \
print('   pmx %s  numpy %s  scipy %s  python %s' % (pmx.__version__, \
numpy.__version__, scipy.__version__, sys.version.split()[0]))"
    awk '{print "   estimators.py sha256 " $1}' \
        <(sha256sum .local/alchemi_env/lib/python3.11/site-packages/pmx/estimators.py)
    # The force fields grompp resolves #include against. Installing pmx does
    # not put these where grompp looks, and a site without them cannot read a
    # single topology this project writes -- which is how ada failed 32 edges
    # in under two minutes before any of them computed a step.
    bash scripts/00e_install_mutff.sh --check | sed 's/^/ /' || true
    echo "== ${HOST}"
    ssh "$HOST" "R=${REMOTE}; \
        \$R/.local/gromacs-2025.6/bin/gmx --version 2>/dev/null \
            | grep -E 'GROMACS version|SIMD instructions|CUDA runtime' | sed 's/^/   /'; \
        \$R/.local/alchemi_env/bin/python -c \"import pmx,numpy,scipy,sys; \
print('   pmx %s  numpy %s  scipy %s  python %s' % (pmx.__version__, numpy.__version__, scipy.__version__, sys.version.split()[0]))\"; \
        sha256sum \$R/.local/alchemi_env/lib/python3.11/site-packages/pmx/estimators.py \
            | awk '{print \"   estimators.py sha256 \" \$1}'; \
        cd \$R && bash scripts/00e_install_mutff.sh --check | sed 's/^/ /' || true"
    echo "== note: SIMD differs by design (Zen 5 AVX_512 vs Zen 3 AVX2_256)."
    echo "   Everything else above must match, estimators.py hash included."
    ;;
move-out|move-in)
    # Carry ONE edge's whole working tree, checkpoints included, so the other
    # site can continue it. UNTESTED across sites: a GROMACS checkpoint holds
    # physical state and should resume under a differently-built gmx of the
    # same version, but mdrun may object. Prefer moving an edge between stages.
    EDGE="${2:?usage: $0 $1 <edge_id> [ff]}"
    FF="${3:-gaff2}"
    SUB="outputs/pmx_runs/${EDGE}/${FF}"
    if [[ "$1" == move-out ]]; then
        echo "== sending ${SUB} to ${HOST} (frames excluded, they are regenerated)"
        ssh "$HOST" "mkdir -p ${REMOTE}/${SUB}"
        rsync -a --info=progress2 --exclude='frames0/' --exclude='frames1/' \
            "$SUB/" "$HOST:$REMOTE/$SUB/"
    else
        echo "== fetching ${SUB} from ${HOST}"
        mkdir -p "$SUB"
        rsync -a --info=progress2 --exclude='frames0/' --exclude='frames1/' \
            "$HOST:$REMOTE/$SUB/" "$SUB/"
    fi
    echo "== done. Rerun 09b for this edge; it resumes from what is there."
    ;;
*)
    sed -n '2,20p' "$0"
    exit 2
    ;;
esac
