#!/usr/bin/env bash
# 09u — Keep this project inside its share of the syntax GPUs, and release held
# work only into slots the project itself freed.
#
# WHY. syntax's `normal` QOS caps gres/gpu at 8 per USER, and the user runs their
# own jobs under the same account. They asked for 6 for this project, leaving 2
# for themselves, and they throttled their own array to exactly 2. A per-user cap
# cannot tell the two apart: if this project leaves work PENDING and one of the
# user's tasks finishes, SLURM can hand that GPU to this project and the user's
# array quietly loses a slot it was promised. Submitting with --hold and
# releasing by hand is what makes that impossible, because a held job is never a
# candidate for a freed GPU.
#
# THE RULE. Count this project's running jobs. Release held tasks only up to
# BUDGET, oldest array first. Never release more than the project has free, and
# never touch a job whose name says it is the user's.
#
#   scripts/09u_slot_warden.sh            # report only
#   scripts/09u_slot_warden.sh --release  # ...and release into free slots
#
# It does NOT touch ada's held arrays (384512, 384513): those are 430 tasks of
# production work whose release is the user's decision, not a slot question, and
# this script only ever looks at the host it is run from.
set -uo pipefail

BUDGET="${ALCHEMI_GPU_BUDGET:-6}"
# Job names belonging to the user's own work, not this project's. Anything not
# matched here is treated as ours -- the safe direction, since miscounting our
# own as theirs would release too much.
THEIRS='prefold'

release=0
[ "${1:-}" = "--release" ] && release=1

mine_running=$(squeue -h -u "$USER" -t R -o '%j' | grep -cv "$THEIRS")
theirs_running=$(squeue -h -u "$USER" -t R -o '%j' | grep -c "$THEIRS")
free=$(( BUDGET - mine_running ))

echo "project running: ${mine_running}/${BUDGET}    user's own: ${theirs_running}    free to release: ${free}"

if [ "$free" -le 0 ]; then
    echo "no free slot; nothing released"
    exit 0
fi

# Held tasks of ours, oldest job id first. %i on a held array element prints the
# array form, which is what scontrol release wants.
mapfile -t held < <(squeue -h -u "$USER" -t PD -o '%i %j %r' \
                    | grep 'JobHeldUser' | grep -v "$THEIRS" | sort -n)

if [ "${#held[@]}" -eq 0 ]; then
    echo "nothing of ours is held"
    exit 0
fi

n=0
for row in "${held[@]}"; do
    [ "$n" -ge "$free" ] && break
    id=$(echo "$row" | awk '{print $1}')
    name=$(echo "$row" | awk '{print $2}')
    # cudabugB is a diagnostic kept deliberately parked; it is not queued work.
    case "$name" in cudabug*) continue;; esac
    if [ "$release" -eq 1 ]; then
        if scontrol release "$id" 2>/dev/null; then
            echo "  released $id ($name)"
            n=$(( n + 1 ))
        else
            echo "  could not release $id ($name)"
        fi
    else
        echo "  would release $id ($name)"
        n=$(( n + 1 ))
    fi
done
[ "$release" -eq 1 ] && echo "released $n task(s)" || echo "(report only; pass --release)"
exit 0
