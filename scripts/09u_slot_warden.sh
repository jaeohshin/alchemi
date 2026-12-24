#!/usr/bin/env bash
# NOT IN USE since 2026-12-24. The rule it enforced (this project takes at most
# 6 of the user's 8 GPUs on syntax) was replaced by the user: the limit is now
# 8 for all of the user's jobs together, and scripts/09w_dispatch.py submits
# only into what their other jobs leave free. Kept because the held-task
# workflow it served is how the protocol tests of December were run.
#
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
# THE RULE. Count this project's running jobs AND the ones it has already
# released that have not started. Release held tasks only up to BUDGET, oldest
# array first. Never release more than the project has free, and never touch a
# job whose name says it is the user's.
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

# A RELEASED TASK IS A CLAIMED SLOT, even while it is PENDING. The budget this
# script protects is on jobs RUNNING at once, and a released task starts the
# moment a GPU frees with nothing left to gate it -- this script is not consulted
# again. Counting only the running ones therefore lets the budget be overshot in
# instalments: on 2026-12-23 at 22:30 the project had 4 running and had already
# released 502822_2, 502823_1 and 502823_2, and the warden read "4/6, free to
# release: 2" and released 502824_1 as well. Eight of ours committed against a
# budget of six, and on a QOS that caps the USER at eight it is the user's own
# two that would have been squeezed out when the GPUs freed. This is the third
# arrival of one mistake -- releasing a whole array, releasing into a budget slot
# that was not a free GPU, and now releasing against a slot already spoken for.
# The invariant is about commitments, not about what happens to be running.
mine_pending=$(squeue -h -u "$USER" -t PD -o '%i|%j|%r' \
               | grep -v "$THEIRS" | grep -vc 'JobHeldUser')
mine_committed=$(( mine_running + mine_pending ))
free=$(( BUDGET - mine_committed ))

# A slot under the budget is not the same as a GPU being free. On 2026-12-23 the
# user's own array sat PENDING with QOSGrpGRES -- a GROUP-level GPU limit, so the
# 2 GPUs this project reserves for them were not actually available to anyone,
# and a task released into a "free" budget slot went to PENDING(Resources)
# instead. From there it competes with their array by priority for the next GPU
# that frees anywhere in the group, which is the same leak as releasing a whole
# array, arriving by a different route.
#
# So: if any of the user's own work is waiting for a GPU, release nothing. The
# next GPU to free is theirs. This can leave the budget unused when the group is
# full, and that is the reservation working rather than failing.
theirs_waiting=$(squeue -h -u "$USER" -t PD -o '%j|%r' | grep "$THEIRS" \
                 | grep -cE 'Resources|Priority|QOSGrpGRES|QOSMaxGRESPerUser')

echo "project committed: ${mine_committed}/${BUDGET} (${mine_running} running, ${mine_pending} released and waiting)    user's own: ${theirs_running} running, ${theirs_waiting} waiting for a GPU    free to release: ${free}"

if [ "$theirs_waiting" -gt 0 ]; then
    echo "the user's own work is queued for a GPU; releasing nothing so the next one is theirs"
    exit 0
fi

if [ "$free" -le 0 ]; then
    echo "no free slot; nothing released"
    exit 0
fi

# Held tasks of ours, oldest job id first.
#
# ONE TASK AT A TIME, NOT ONE ARRAY. squeue prints a held array as a range,
# 502821_[1-2], and `scontrol release` on that form releases EVERY element. The
# first run of this script did exactly that: one GPU was free, task 1 started,
# and task 2 went to PENDING with QOSMaxGRESPerUser -- actively queued, and so
# first in line for the next free GPU including one the user's own array frees.
# That is precisely the leak the --hold submission exists to prevent, so the
# range is expanded here and released element by element.
expand_tasks() {
    # "502821_[1-2,5%3] name" -> "502821_1 name", "502821_2 name", "502821_5 name"
    # Anything without a range passes through unchanged.
    local id="$1" name="$2" base range part t
    if [[ "$id" != *"["* ]]; then
        printf '%s %s\n' "$id" "$name"
        return
    fi
    base="${id%%_*}"
    range="${id#*[}"
    range="${range%%]*}"
    range="${range%%\%*}"
    for part in ${range//,/ }; do
        if [[ "$part" == *-* ]]; then
            for t in $(seq "${part%%-*}" "${part##*-}"); do
                printf '%s_%s %s\n' "$base" "$t" "$name"
            done
        else
            printf '%s_%s %s\n' "$base" "$part" "$name"
        fi
    done
}

mapfile -t held < <(
    squeue -h -u "$USER" -t PD -o '%i|%j|%r' | grep 'JobHeldUser' \
    | grep -v "$THEIRS" | sort -n \
    | while IFS='|' read -r id name _; do
        expand_tasks "$id" "$name"
      done)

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
