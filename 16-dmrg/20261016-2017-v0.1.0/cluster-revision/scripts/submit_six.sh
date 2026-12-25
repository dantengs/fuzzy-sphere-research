#!/bin/bash
# Submit the six targets of one config; S waits for vacuum (afterok).
# Do not pass --dependency in the extra args: S needs its own afterok on vacuum.
#   bash scripts/submit_six.sh configs/N8_cluster.toml 64 60G [extra sbatch args, e.g. -p normal]
set -euo pipefail
CONFIG=$1; CPUS=${2:-64}; MEM=${3:-60G}
EXTRA=("${@:4}")
ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"; mkdir -p logs
sub() {  # target [afterok-jobid]
  local dep=()
  if [ -n "${2:-}" ]; then dep=(--dependency=afterok:$2); fi
  sbatch --parsable -J "fs_${1}" --cpus-per-task="$CPUS" --mem="$MEM" --hint=nomultithread \
         --no-requeue "${dep[@]}" "${EXTRA[@]}" scripts/run_target_generic.sbatch "$CONFIG" "$1"
}
VAC=$(sub vacuum)
echo "vacuum $VAC"
for t in V T14 current stress; do echo "$t $(sub "$t")"; done
echo "S $(sub S "$VAC")"
