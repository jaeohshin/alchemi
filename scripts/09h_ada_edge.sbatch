#!/usr/bin/env bash
#SBATCH --job-name=rbfe
#SBATCH --partition=normal
#SBATCH --gres=gpu:RTX4090:1
#SBATCH --cpus-per-task=10
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --requeue
#SBATCH --output=logs/rbfe_%A_%a.out
#SBATCH --error=logs/rbfe_%A_%a.out
#
# One SLURM array task = one edge of the perturbation network, both legs.
#
#   sbatch --array=1-12 scripts/09h_ada_edge.sbatch jobs.txt gaff2
#
# ON SYNTAX, the same file, with the resource lines overridden on the command
# line -- sbatch arguments beat #SBATCH directives, so there is no second copy
# of this script to drift out of step with the first:
#
#   sbatch --partition=a40 --gres=gpu:1 --array=1-5 \
#          scripts/09h_ada_edge.sbatch jobs.txt gaff2
#
# WITHOUT A JOB LIST (since 2026-12-24), which is how 09w_dispatch.py submits:
#
#   sbatch scripts/09h_ada_edge.sbatch next [replicates] [hours]
#
# The job is given no edge. When it starts -- which on ada can be days after it
# was submitted -- it asks the shared record (09v) for the first run nobody has
# taken, takes it, and goes on taking runs until `hours` (default 12) have
# passed. A job that names its run at submission holds that run for as long as
# it waits in the queue; this one holds nothing until it has a GPU.
# `replicates` (default 1, or a list such as 1,2) says which it may take. Both
# are arguments and not environment variables because sbatch --export splits
# its value on commas, and a list of replicates has commas in it.
#
# ALCHEMI_CAMPAIGN_ARGS passes arguments to 09g itself (before the --), for
# options that change how the run is built rather than how it is run:
#
#   sbatch --export=ALL,ALCHEMI_CAMPAIGN_ARGS="--minimise-end-states" ...
#
# ALCHEMI_EXTRA_ARGS passes further arguments through to 09b, for protocol
# experiments that vary one setting against an otherwise identical run:
#
#   sbatch --export=ALL,ALCHEMI_EXTRA_ARGS="--complex-equil-ns 15" ...
#
# Unquoted on purpose where it is used, so a multi-word value splits into
# separate arguments. It is a deliberate knob for a controlled comparison, not
# a route around the protocol: whatever it sets lands in the run's own
# edge_summary.json (equil_ns_complex, equil_ns_water, switch_ps, n_switches),
# so a run always says what it actually did. Note what does NOT guard this --
# 09b's assert_protocol checks the mdp's physics keys, the cutoffs, thermostat
# and constraints, and says nothing about how long a run is. Sampling length is
# recorded, not asserted.
#
# a40 by preference over a10: measured at 167.5 vs 143.4 ns/day per run with
# two concurrent mdruns per GPU, against the desktop 4090's 254.7. The QOS caps
# this user at 8 GPUs cluster-wide, so %N must respect that across ALL
# simultaneously released arrays, not each one separately.
#
# jobs.txt holds one job per line, as "<edge_id> [replicate]"; the array index
# selects the line, so the array range must match the file's length. Submit
# nothing without checking that. One line per (edge, replicate) rather than per
# edge, because the three replicates of an edge are independent runs and should
# be free to land on different nodes at different times -- that is the whole
# point of them. Build the file with:
#
#   for r in 2 3; do awk -v r=$r '{print $1, r}' edges.txt; done > jobs.txt
#
# Replicates 2 and 3, because replicate 1 belongs to the desktop -- see the
# division of work in 09k_worker.sh. ada's availability is not ours to predict,
# and this split means that if no task here ever runs, replicate 1 still
# completes and all 54 cycles still close.
#
# WHY THESE RESOURCES
#   --gres=gpu:RTX4090:1
#                       (ada only; overridden to --gres=gpu:1 on syntax, whose
#                       partitions are already per-model.) One GPU per edge. The switches are independent, so more
#                       GPUs are better spent on more edges in parallel than on
#                       splitting one edge. The model is named on purpose: this
#                       project's GROMACS was built with sm_89 cubins and no
#                       PTX, so it would not start on ada-004's RTX6000 if that
#                       card is the Ampere A6000 (sm_86). 16 of the cluster's
#                       22 GPUs are 4090s, which is enough.
#   --cpus-per-task=10  ada-001/002 carry 6 GPUs across 64 cores, so ~10 cores is
#                       this job's fair share of a node. The alchemical non-bonded
#                       kernel runs on the CPU and is about half of a switch's wall
#                       time, so cores matter nearly as much as the GPU: par is
#                       derived from whatever SLURM actually grants, below.
#   --time=24:00:00     matches what other users on this cluster request. A tier-C
#                       edge took 3.4 h on 12 desktop cores, so this is generous.
#   --requeue           safe: both stages of 09b resume. Switching keeps every
#                       complete dH/dl file and discards truncated ones;
#                       equilibration continues with mdrun -cpi -append from its
#                       last checkpoint. A requeue therefore costs at most the
#                       work since the last checkpoint -- GROMACS writes one every
#                       15 minutes by default.
#
# HOW THIS QUEUE ACTUALLY SCHEDULES, measured with scontrol show config:
#
#   PriorityWeightAge, FairShare, JobSize, QOS, Partition, Assoc -- all 0.
#   Every job therefore has priority 1 and the order is strict FIFO by job id.
#   Nothing earns a better place: not a small request, not an unused share, not
#   waiting. Only submitting earlier.
#
#   PreemptMode = OFF. Once a task starts it runs to the end; --requeue covers
#   node failure, nothing else.
#
#   SchedulerType = sched/backfill, but every pending job on this cluster asks
#   for exactly one GPU, so no reservation gap ever opens and backfill has
#   nothing to fill. Declaring --time buys no advantage here. It is kept
#   because it is honest and costs nothing.
#
#   MaxTime = UNLIMITED and DefaultTime = NONE, so most people submit with no
#   time limit at all. Their jobs end when they end.
#
# Which leads to the way this project queues work, and it is the local idiom --
# half the queue is in JobHeldUser at any time:
#
#   sbatch --hold --array=1-216%6 scripts/09h_ada_edge.sbatch jobs_r23.txt gaff2
#
# --hold fixes the job id, and so the place in line, while the tasks consume
# nothing and block nobody. Release them when the work is actually ready:
#
#   scontrol release <jobid>
#
# %6 caps how many run at once. All 432 tasks can sit in the queue holding
# their positions without ever taking more than 6 of the cluster's 16 4090s --
# which matters in a FIFO queue with no fairshare, where everything anyone
# submits later waits behind us.
#
# ada's policy is that jobs go through SLURM. The login node has two idle
# 4090s and they are not ours to take: measured there, equilibration ran at 20
# ps/min against the desktop's 230 -- 11.5x slower, because the node caps at
# 3.74 GHz and is shared with everyone's interactive work. Even setting the
# policy aside it was never worth having.
set -euo pipefail

EDGE_FILE="${1:?usage: sbatch --array=... 09h_ada_edge.sbatch <job_list_file> [ff] [replicate]}"
FF="${2:-gaff2}"
DEFAULT_REP="${3:-1}"
ROOT="/gpfs/jaeohshin/work/alchemi"

cd "$ROOT"
mkdir -p logs

TAKE_NEXT=0
if [[ "$EDGE_FILE" == "next" ]]; then
    TAKE_NEXT=1
    EDGE="(the next run nobody has taken)"
    REP="${2:-1}"
    TAKE_HOURS="${3:-12}"
    ONLY_FILE="${4:-}"
    FF="gaff2 first, then openff230"
else
    LINE="$(sed -n "${SLURM_ARRAY_TASK_ID:?a job list needs --array}p" "$EDGE_FILE")"
    if [[ -z "$LINE" ]]; then
        echo "no job on line ${SLURM_ARRAY_TASK_ID} of ${EDGE_FILE}" >&2
        exit 2
    fi
    read -r EDGE REP _ <<< "$LINE"
    REP="${REP:-$DEFAULT_REP}"
    if ! [[ "$REP" =~ ^[0-9]+$ ]]; then
        echo "bad replicate '${REP}' on line ${SLURM_ARRAY_TASK_ID}" >&2
        exit 2
    fi
fi

NTOMP=2
CPUS="${SLURM_CPUS_PER_TASK:-10}"
PAR=$(( CPUS / NTOMP ))
(( PAR < 1 )) && PAR=1

echo "=== edge ${EDGE} [${FF}] r${REP} on $(hostname), job ${SLURM_JOB_ID}"
echo "    cores granted: ${CPUS} -> par=${PAR} x ntomp=${NTOMP}"
echo "    GPU: ${CUDA_VISIBLE_DEVICES:-unset}"
nvidia-smi --query-gpu=index,name,memory.used --format=csv,noheader || true

# One place decides the toolchain, on both sites (Principle 3). It also pins
# CUDA 12.9 explicitly, which a bare `module load` does not achieve here.
ALCHEMI_QUIET=1 source scripts/00f_env.sh
alchemi_versions
PY="${ALCHEMI_ENV}/bin/python"

# CUDA MPS, without which concurrent switches only time-slice the GPU (measured:
# 3.09x on the switching stage with it, 1.26x without). The pipe directory is
# keyed to the job so two array tasks landing on the same node do not share a
# daemon -- untested on this cluster, and the first thing to suspect if
# concurrent switches are no faster than serial ones here.
export MPS_ROOT="/tmp/alchemi-mps-${SLURM_JOB_ID}"
export CUDA_MPS_PIPE_DIRECTORY="${MPS_ROOT}/pipe"
export CUDA_MPS_LOG_DIRECTORY="${MPS_ROOT}/log"
mkdir -p "$CUDA_MPS_PIPE_DIRECTORY" "$CUDA_MPS_LOG_DIRECTORY"
# Not fatal if it will not start. MPS is a speed optimisation -- without it
# concurrent switches time-slice the GPU and the edge takes about 2.5x longer,
# but every number it produces is the same. On a cluster where MPS is
# disallowed, or where another user's daemon already owns the device, `set -e`
# on this line would throw away the whole edge to save nothing.
if ! nvidia-cuda-mps-control -d; then
    echo "    !! MPS would not start; continuing without it (slower, not wrong)"
fi
# The daemon inherits SLURM's CUDA_VISIBLE_DEVICES and so serves exactly the
# GPU this job was granted. Its clients then see only that one device, and see
# it as index 0 -- a client that asks again for the physical index finds no GPU
# at all and mdrun stops with "no GPU is detected". Measured on ada's login
# node: daemon started with 1 and client with 1 gives no GPU, client with 0
# gives "1 compatible GPU".
echo "    MPS serving CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}; \
clients will use 0"
export CUDA_VISIBLE_DEVICES=0
cleanup() {
    echo quit | nvidia-cuda-mps-control 2>/dev/null || true
    # Keep the MPS SERVER's log before the directory goes. The CUDA error
    # GROMACS prints is the client's view of a fault; this is the server's,
    # and it is the only place a client crash is recorded from the other side.
    # Three tier-B runs died with CUDA 700/717 and all three had their server
    # log deleted on this line, which is why fourteen isolated reruns could
    # clear every suspect and still leave the fault unexplained (notes/04_evidence_and_verdicts.md
    # sections 5q-5v). Decided as B5 on 2026-12-24. Copying costs a few kB and
    # changes no simulation parameter; the rm stays so /tmp does not fill.
    if [ -d "$CUDA_MPS_LOG_DIRECTORY" ]; then
        keep="${ROOT}/logs/mps/${SLURM_JOB_ID:-nojob}_${SLURM_ARRAY_TASK_ID:-0}"
        mkdir -p "$keep" \
            && cp -a "$CUDA_MPS_LOG_DIRECTORY/." "$keep/" 2>/dev/null \
            && echo "    MPS server log kept at $keep"
    fi
    rm -rf "$MPS_ROOT"
}
trap cleanup EXIT

# Everything below goes through the campaign queue rather than calling 09a and
# 09b directly, so a SLURM task gets the same machinery as a desktop worker:
# the lock (which does work here -- every ada node sees the same /gpfs), the
# retry cap, the disk housekeeping, the replicate aggregation, and a clean stop
# that lets GROMACS checkpoint before the job dies. scancel and a --requeue
# preemption therefore cost almost nothing.
#
# --limit 1 with --only and --replicates pins the task to the one run its array
# index names. If that run is already finished the task exits immediately,
# which is what makes resubmitting a whole array after a partial failure safe.
if (( TAKE_NEXT )); then
    # Take whatever is first in the shared list (filtered to --only when a
    # priority edge file is given), one force field before the other, and keep
    # taking for the hours given.
    ONLY_OPT=()
    [[ -n "${ONLY_FILE:-}" ]] && ONLY_OPT=(--only "$ONLY_FILE")
    $PY -u scripts/09g_campaign.py --run \
        --replicates "$REP" --ff-major \
        "${ONLY_OPT[@]}" \
        --take-for-hours "$TAKE_HOURS" \
        --site "${ALCHEMI_SITE}-${SLURM_JOB_ID}" \
        ${ALCHEMI_CAMPAIGN_ARGS:-} \
        -- --par "$PAR" --ntomp "$NTOMP" --eq-ntomp "$(( CPUS / 2 ))" \
        ${ALCHEMI_EXTRA_ARGS:-}
else
    $PY -u scripts/09g_campaign.py --run \
        --only "$EDGE" --ff "$FF" --replicates "$REP" --limit 1 \
        --site "${ALCHEMI_SITE}-${SLURM_JOB_ID}" \
        ${ALCHEMI_CAMPAIGN_ARGS:-} \
        -- --par "$PAR" --ntomp "$NTOMP" --eq-ntomp "$(( CPUS / 2 ))" \
        ${ALCHEMI_EXTRA_ARGS:-}
fi

echo "=== edge ${EDGE} [${FF}] r${REP} finished $(date -Is)"
