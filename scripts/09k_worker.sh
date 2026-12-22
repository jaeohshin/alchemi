#!/usr/bin/env bash
# 09k — Start a campaign worker on this machine.
#
# One worker per GPU. It takes runs from the 09g queue until none are left,
# so it needs no arguments and no memory of what came before: the queue is on
# disk, and a reboot costs exactly this one command.
#
#   nohup nice -n 6 scripts/09k_worker.sh > logs/worker.log 2>&1 &
#
# Why the charge bridges go first: they are the four edges carrying a net
# charge change, handled with a co-alchemical ion, and the only ones whose
# correctness is not yet settled -- the water leg of A_052__A_052_q2 showed a
# BAR Conv of +0.63 (6 sigma from zero) under the previous protocol, and the
# question of whether its equilibration is long enough is still open. Seeing
# them early decides that question while there is still time to act on it;
# left in tier order they would be the last 8 runs of replicate 1.
#
# RESERVED CORES: 4 of 16 on the desktop, so the machine stays usable for
# other work. On a SLURM node drop --reserve-cores; the scheduler already
# decided how many cores this job has.
set -euo pipefail
cd "$(dirname "$0")/.."

ALCHEMI_QUIET=1 source scripts/00f_env.sh
PY="${ALCHEMI_ENV}/bin/python"
mkdir -p logs

RESERVE=()
if [[ "${ALCHEMI_SITE:-}" == "desktop" ]]; then
    RESERVE=(--reserve-cores "${ALCHEMI_RESERVE_CORES:-4}")
fi

BRIDGES=$(awk -F, '$8==1 {printf "%s,", $1}' outputs/network/production_plan.csv \
          | sed 's/,$//')

echo "=== worker on ${ALCHEMI_SITE:-$(hostname)} starting $(date -Is)"
alchemi_versions

echo "=== pass 1: the four charge bridges"
$PY -u scripts/09g_campaign.py --run --only "$BRIDGES" \
    -- --ntomp 2 "${RESERVE[@]}"

echo "=== pass 2: the rest of the network"
$PY -u scripts/09g_campaign.py --run -- --ntomp 2 "${RESERVE[@]}"

$PY scripts/10_status.py
echo "=== worker finished $(date -Is)"
