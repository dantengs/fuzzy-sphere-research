#!/bin/bash
# Submit all spectrum + OPE targets of one config with the right dependencies, then the OPE job.
#   bash scripts/submit_all.sh CONFIG [CPUS=64] [MEM=60G] [MEM_S1=120G] [extra sbatch args...]
# vacuum -> {S, phi00} -> T00 ; S -> stress00 ; V, T14, current, stress independent ; ope afterok S,T00,stress00.
set -euo pipefail
CONFIG=$1; CPUS=${2:-64}; MEM=${3:-60G}; MEM1=${4:-120G}
EXTRA=("${@:5}")
ROOT=$(cd "$(dirname "$0")/.." && pwd); cd "$ROOT"; mkdir -p logs
sub() {  # target mem [dependency]
  local dep=(); [ -n "${3:-}" ] && dep=(--dependency=afterok:$3)
  sbatch --parsable -J "fs_${1}" --cpus-per-task="$CPUS" --mem="$2" --hint=nomultithread --no-requeue \
         "${dep[@]}" "${EXTRA[@]}" scripts/run_target_generic.sbatch "$CONFIG" "$1"
}
VAC=$(sub vacuum "$MEM");            echo "vacuum $VAC"
S=$(sub S "$MEM" "$VAC");            echo "S $S"
PHI=$(sub phi00 "$MEM" "$VAC");      echo "phi00 $PHI"
T00=$(sub T00 "$MEM" "$PHI");        echo "T00 $T00"
ST0=$(sub stress00 "$MEM" "$S");    echo "stress00 $ST0"
for t in V current; do echo "$t $(sub $t "$MEM1")"; done
for t in T14 stress; do echo "$t $(sub $t "$MEM")"; done
OPE=$(sbatch --parsable -J fs_ope --cpus-per-task=${OPE_CPUS:-16} --mem=${OPE_MEM:-40G} --hint=nomultithread --no-requeue \
      --dependency=afterok:$S:$T00:$ST0 "${EXTRA[@]}" scripts/ope_job.sbatch "$CONFIG")
echo "ope $OPE"
