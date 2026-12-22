#!/usr/bin/env bash
# 00d — Start/stop the CUDA MPS (Multi-Process Service) daemon.
#
# Why this exists
# ---------------
# The pmx switching stage is a large number of short, independent gmx mdrun jobs.
# Each one is too small to saturate an RTX 4090, and GROMACS computes *perturbed*
# (alchemical) non-bonded forces on the CPU, so a single switch leaves the GPU
# around half idle.
#
# Running several switches at once only helps if the GPU can execute their kernels
# concurrently. Without MPS, CUDA contexts from separate processes are time-sliced,
# so concurrency buys almost nothing (measured: 11.6 -> 10.5 s/switch, 1.1x).
# With MPS the kernels genuinely overlap (measured: 11.6 -> 3.9 s/switch, 3.0x).
#
# MPS is physics-neutral: it changes kernel scheduling, not arithmetic. Verified by
# comparing dH/dl from one fixed-seed tpr run alone vs under 8-way MPS load — the
# difference was no larger than running it alone twice (GROMACS GPU runs are not
# bitwise reproducible because force reduction uses atomics), while the same tpr on
# CPU only was bitwise identical, confirming the seed was genuinely fixed.
#
# Usage
#   source scripts/00d_mps.sh start    # exports the pipe/log dirs into your shell
#   scripts/00d_mps.sh status
#   scripts/00d_mps.sh stop
#
# "start" must be sourced (or the exported variables re-exported) so that the gmx
# processes inherit CUDA_MPS_PIPE_DIRECTORY and attach to the daemon.

MPS_ROOT="${MPS_ROOT:-$HOME/.cache/alchemi-mps}"
export CUDA_MPS_PIPE_DIRECTORY="$MPS_ROOT/pipe"
export CUDA_MPS_LOG_DIRECTORY="$MPS_ROOT/log"

# Liveness is asked of THIS pipe directory, not of the process table. ada's
# login node has two 4090s and therefore wants two daemons, one per GPU with
# its own pipe directory and its own CUDA_VISIBLE_DEVICES; a plain pgrep for
# nvidia-cuda-mps-control would see the first daemon and refuse to start the
# second, leaving the second GPU's switches silently time-sliced.
_mps_running() {
    [[ -e "$CUDA_MPS_PIPE_DIRECTORY/control" ]] || return 1
    echo get_default_active_thread_percentage \
        | timeout 5 nvidia-cuda-mps-control >/dev/null 2>&1
}

case "${1:-status}" in
  start)
    mkdir -p "$CUDA_MPS_PIPE_DIRECTORY" "$CUDA_MPS_LOG_DIRECTORY"
    if _mps_running; then
        echo "MPS already running (pipe: $CUDA_MPS_PIPE_DIRECTORY)"
    else
        nvidia-cuda-mps-control -d
        sleep 2
        if _mps_running; then
            echo "MPS started (pipe: $CUDA_MPS_PIPE_DIRECTORY)"
        else
            echo "MPS failed to start; check $CUDA_MPS_LOG_DIRECTORY" >&2
            exit 1
        fi
    fi
    ;;
  stop)
    if _mps_running; then
        echo quit | nvidia-cuda-mps-control
        sleep 1
        _mps_running && echo "MPS still running" >&2 || echo "MPS stopped"
    else
        echo "MPS not running"
    fi
    ;;
  status)
    if _mps_running; then
        echo "MPS running (pipe: $CUDA_MPS_PIPE_DIRECTORY)"
        nvidia-smi --query-gpu=utilization.gpu,power.draw,memory.used \
                   --format=csv,noheader
    else
        echo "MPS not running"
    fi
    ;;
  *)
    echo "usage: $0 {start|stop|status}" >&2
    exit 2
    ;;
esac
