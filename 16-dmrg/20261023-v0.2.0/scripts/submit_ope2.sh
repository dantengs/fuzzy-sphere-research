#!/bin/bash
# Add the phase-2 OPE pieces to an already submitted chain: stress00 (afterok S) and ope (afterok S,T00,stress00).
#   bash scripts/submit_ope2.sh CONFIG S_JOBID T00_JOBID [CPUS=64] [MEM=60G] [extra sbatch args...]
# A finished job id may be given as 0 (no dependency on it).
set -euo pipefail
CONFIG=$1; SJ=$2; TJ=$3; CPUS=${4:-64}; MEM=${5:-60G}; EXTRA=("${@:6}")
ROOT=$(cd "$(dirname "$0")/.." && pwd); cd "$ROOT"; mkdir -p logs
dep() { local d=""; for j in "$@"; do [ "$j" != 0 ] && d="$d:$j"; done; [ -n "$d" ] && echo "--dependency=afterok$d"; }
ST0=$(sbatch --parsable -J fs_stress00 --cpus-per-task="$CPUS" --mem="$MEM" --hint=nomultithread --no-requeue \
      $(dep "$SJ") "${EXTRA[@]}" scripts/run_target_generic.sbatch "$CONFIG" stress00)
echo "stress00 $ST0"
OPE=$(sbatch --parsable -J fs_ope --cpus-per-task=${OPE_CPUS:-16} --mem=${OPE_MEM:-40G} --hint=nomultithread --no-requeue \
      $(dep "$SJ" "$TJ" "$ST0") "${EXTRA[@]}" scripts/ope_job.sbatch "$CONFIG")
echo "ope $OPE"
