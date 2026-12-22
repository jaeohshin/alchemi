#!/usr/bin/env bash
#SBATCH --job-name=rbfe
#SBATCH --partition=normal
#SBATCH --gres=gpu:1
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
# jobs.txt holds one job per line, as "<edge_id> [replicate]"; the array index
# selects the line, so the array range must match the file's length. Submit
# nothing without checking that. One line per (edge, replicate) rather than per
# edge, because the three replicates of an edge are independent runs and should
# be free to land on different nodes at different times -- that is the whole
# point of them. Build the file with:
#
#   for r in 1 2 3; do awk -v r=$r '{print $1, r}' edges.txt; done > jobs.txt
#
# WHY THESE RESOURCES
#   --gres=gpu:1        one 4090 per edge. The switches are independent, so more
#                       GPUs are better spent on more edges in parallel than on
#                       splitting one edge.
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
# NOTE: this script has not yet been run on ada. Nothing here has been validated
# against the real scheduler -- treat the first submission as a test.
set -euo pipefail

EDGE_FILE="${1:?usage: sbatch --array=... 09h_ada_edge.sbatch <job_list_file> [ff] [replicate]}"
FF="${2:-gaff2}"
DEFAULT_REP="${3:-1}"
ROOT="/gpfs/jaeohshin/work/alchemi"

cd "$ROOT"
mkdir -p logs

LINE="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$EDGE_FILE")"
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
nvidia-cuda-mps-control -d
cleanup() {
    echo quit | nvidia-cuda-mps-control 2>/dev/null || true
    rm -rf "$MPS_ROOT"
}
trap cleanup EXIT

# Build the edge if this is its first run here; 09a is idempotent and skips a
# complete setup. Every leg gets a 1.5 nm buffer to the box wall (see 09a).
$PY -u scripts/09a_setup_pmx_edge.py --edge "$EDGE" --ff "$FF" --replicate "$REP"

$PY -u scripts/09b_run_pmx_edge.py --edge "$EDGE" --ff "$FF" --replicate "$REP" \
    --par "$PAR" --ntomp "$NTOMP" --eq-ntomp "$(( CPUS / 2 ))"

$PY -u scripts/09e_check_finite_size.py --edge "$EDGE" --ff "$FF" \
    --replicate "$REP" || true

# Fold this replicate in with whichever of its siblings have already landed.
# Safe to run while the others are still going: it reports n_replicates and
# flags anything short of three, so a partial aggregate cannot pass for final.
$PY -u scripts/09j_aggregate_replicates.py --edge "$EDGE" --ff "$FF" || true

echo "=== edge ${EDGE} [${FF}] r${REP} finished $(date -Is)"
