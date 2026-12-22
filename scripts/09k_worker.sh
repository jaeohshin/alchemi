#!/usr/bin/env bash
# 09k — Start a campaign worker on this machine.
#
# One worker per GPU. It takes runs from the 09g queue until none are left,
# so it needs no arguments and no memory of what came before: the queue is on
# disk, and a reboot costs exactly this one command.
#
#   nohup nice -n 6 scripts/09k_worker.sh > logs/worker.log 2>&1 &
#
# Two GPUs on one machine means two workers, each pinned to its own GPU and
# its own MPS daemon:
#
#   ALCHEMI_GPU=0 nohup nice -n 6 scripts/09k_worker.sh > logs/worker0.log 2>&1 &
#   ALCHEMI_GPU=1 nohup nice -n 6 scripts/09k_worker.sh > logs/worker1.log 2>&1 &
#
# They cannot collide: 09g locks each run with an atomic mkdir, and a lock
# records the host and pid that hold it.
#
# ACROSS SITES the lock is no help -- the desktop writes to /data and ada to
# /gpfs, so neither sees the other's locks, and ada's first worker duly took a
# run the desktop was 40 minutes into. The two sites are kept apart by
# replicate, not by shard:
#
#   desktop          ALCHEMI_REPLICATES=1     (216 runs)
#   ada, via SLURM   replicates 2 and 3       (432 runs, 09h_ada_edge.sbatch)
#
# Split this way rather than by hash because ada's availability is not ours to
# predict -- all 22 cluster GPUs are allocated and 74 jobs are queued ahead of
# us. If ada never runs a single task, replicate 1 still completes here, all 54
# cycles close, and there is something to submit. A hash split would instead
# leave holes scattered through every replicate and nothing finished.
#
# ALCHEMI_SHARD=I/N is still available for two workers that share a GPU budget
# but not a filesystem; it is simply not what divides desktop from ada today.
#
# Why the charge bridges go first: they are the four edges carrying a net
# charge change, handled with a co-alchemical ion, and the only ones whose
# correctness is not yet settled -- the water leg of A_052__A_052_q2 showed a
# BAR Conv of +0.63 (6 sigma from zero) under the previous protocol, and the
# question of whether its equilibration is long enough is still open. Seeing
# them early decides that question while there is still time to act on it;
# left in tier order they would be the last 8 runs of replicate 1.
#
# CORES
#   desktop  --reserve-cores 4, so 12 of 16 cores work and the machine stays
#            usable for other things.
#   ada      an explicit budget, because the login node has 64 cores and is
#            shared with other people: --reserve-cores there would hand one
#            worker 30 concurrent switches. ALCHEMI_WORKER_CORES (default 12)
#            sets it; two workers at 12 take 24 of 64.
#   SLURM    the scheduler already decided. Set ALCHEMI_WORKER_CORES to
#            $SLURM_CPUS_PER_TASK, or use 09h_ada_edge.sbatch, which does.
set -euo pipefail
cd "$(dirname "$0")/.."

ALCHEMI_QUIET=1 source scripts/00f_env.sh
PY="${ALCHEMI_ENV}/bin/python"
mkdir -p logs

SCOPE=()
[[ -n "${ALCHEMI_SHARD:-}" ]] && SCOPE+=(--shard "${ALCHEMI_SHARD}")
[[ -n "${ALCHEMI_REPLICATES:-}" ]] && SCOPE+=(--replicates "${ALCHEMI_REPLICATES}")

NTOMP="${ALCHEMI_NTOMP:-2}"
BUDGET=()
if [[ "${ALCHEMI_SITE:-}" == "desktop" && -z "${ALCHEMI_WORKER_CORES:-}" ]]; then
    BUDGET=(--reserve-cores "${ALCHEMI_RESERVE_CORES:-4}")
else
    CORES="${ALCHEMI_WORKER_CORES:-12}"
    BUDGET=(--par "$(( CORES / NTOMP ))" --eq-ntomp "$(( CORES / 2 ))")
fi

# One GPU per worker, each with its own MPS daemon. Without MPS the concurrent
# switches only time-slice the GPU (measured: 3.09x with, 1.26x without), and
# without a per-GPU pipe directory the second worker would attach to the first
# worker's daemon and so to the first GPU.
#
# The index is applied TWICE, and not with the same value, which is the trap
# here. The daemon is started with the physical index, so it serves that one
# GPU. Its clients then see only the server's devices, renumbered from zero --
# so a client that also asks for CUDA_VISIBLE_DEVICES=1 finds no GPU at all
# and mdrun stops with "Cannot run short-ranged nonbonded interactions on a
# GPU because no GPU is detected". Measured on ada: daemon started with 1,
# client with 1 -> no GPU; client with 0 -> "1 compatible GPU".
GPU_TAG="all"
if [[ -n "${ALCHEMI_GPU:-}" ]]; then
    export MPS_ROOT="${HOME}/.cache/alchemi-mps-gpu${ALCHEMI_GPU}"
    GPU_TAG="${ALCHEMI_GPU}"
    CUDA_VISIBLE_DEVICES="${ALCHEMI_GPU}" source scripts/00d_mps.sh start
    export CUDA_VISIBLE_DEVICES=0
else
    source scripts/00d_mps.sh start
fi

echo "=== worker on ${ALCHEMI_SITE:-$(hostname)} gpu ${GPU_TAG} starting $(date -Is)"
echo "    ntomp ${NTOMP}, budget: ${BUDGET[*]}, scope: ${SCOPE[*]:-everything}"
alchemi_versions

BRIDGES=$(awk -F, '$8==1 {printf "%s,", $1}' outputs/network/production_plan.csv \
          | sed 's/,$//')

echo "=== pass 1: the four charge bridges"
$PY -u scripts/09g_campaign.py --run --only "$BRIDGES" "${SCOPE[@]}" \
    -- --ntomp "$NTOMP" "${BUDGET[@]}"

echo "=== pass 2: the rest of the network"
$PY -u scripts/09g_campaign.py --run "${SCOPE[@]}" \
    -- --ntomp "$NTOMP" "${BUDGET[@]}"

$PY scripts/10_status.py
echo "=== worker finished $(date -Is)"
