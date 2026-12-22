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
#   sbatch --array=1-4 scripts/09h_ada_edge.sbatch edges.txt gaff2
#
# edges.txt holds one edge_id per line; the array index selects the line, so the
# array range must match the file's length. Submit nothing without checking that.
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
#                       edge took 3.7 h on 12 desktop cores, so this is generous --
#                       deliberately, because equilibration is NOT resumable (see
#                       the caveat at the end).
#   --requeue           safe because the switching stage resumes: 09b keeps every
#                       complete dH/dl file and discards truncated ones.
#
# NOTE: this script has not yet been run on ada. Nothing here has been validated
# against the real scheduler -- treat the first submission as a test.
set -euo pipefail

EDGE_FILE="${1:?usage: sbatch --array=... 09h_ada_edge.sbatch <edge_list_file> [ff]}"
FF="${2:-gaff2}"
ROOT="/gpfs/jaeohshin/work/alchemi"

cd "$ROOT"
mkdir -p logs

EDGE="$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$EDGE_FILE")"
if [[ -z "$EDGE" ]]; then
    echo "no edge on line ${SLURM_ARRAY_TASK_ID} of ${EDGE_FILE}" >&2
    exit 2
fi

NTOMP=2
CPUS="${SLURM_CPUS_PER_TASK:-10}"
PAR=$(( CPUS / NTOMP ))
(( PAR < 1 )) && PAR=1

echo "=== edge ${EDGE} [${FF}] on $(hostname), job ${SLURM_JOB_ID}"
echo "    cores granted: ${CPUS} -> par=${PAR} x ntomp=${NTOMP}"
echo "    GPU: ${CUDA_VISIBLE_DEVICES:-unset}"
nvidia-smi --query-gpu=index,name,memory.used --format=csv,noheader || true

module load cuda/12.9.1
export PATH="${ROOT}/.local/gromacs-2025.6/bin:${PATH}"
PY="${ROOT}/.local/alchemi_env/bin/python"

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
# complete setup. Charge bridges get the wider box by default (see 09a).
$PY -u scripts/09a_setup_pmx_edge.py --edge "$EDGE" --ff "$FF"

$PY -u scripts/09b_run_pmx_edge.py --edge "$EDGE" --ff "$FF" \
    --par "$PAR" --ntomp "$NTOMP" --eq-ntomp "$(( CPUS / 2 ))"

$PY -u scripts/09e_check_finite_size.py --edge "$EDGE" --ff "$FF" || true

echo "=== edge ${EDGE} [${FF}] finished $(date -Is)"

# CAVEAT, not yet addressed: equilibration does not resume. 09b reuses an
# equilibration only when its final .gro exists, so a job killed during the
# 12 ns end-state runs repeats them from zero (~1 h). Surviving a requeue
# cleanly would need mdrun -cpi; until then keep --time generous rather than
# tight, and do not rely on --requeue to make a short limit safe.
