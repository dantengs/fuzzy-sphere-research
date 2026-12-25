#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
base=$root/transfer_general
run=$base/reduce1
test ! -e "$run/errors.json"
test "$SLURM_CPUS_PER_TASK" = 256
sha256sum --quiet -c "$run/inputs.sha256"
sha256sum --quiet -c "$base/n8v1/inputs.sha256"
(cd "$base/n8v1/outer" && sha256sum --quiet -c outer.lock)
export PYTHONPATH="$base/e1/src:$root/p03"
export OMP_NUM_THREADS=256 OMP_DYNAMIC=false OMP_PLACES=cores OMP_PROC_BIND=spread
hostname
date -u --iso-8601=seconds
srun --nodes=1 --ntasks=1 --cpus-per-task=256 --cpu-bind=cores \
    "$py" -B "$root/p08/cluster/timed.py" "$run/audit.time" "$py" -B "$run/src/reduce_audit.py" \
    "$base/n8v1/outer" "$run/errors.json" "$SLURM_CPUS_PER_TASK"
(cd "$run" && sha256sum errors.json audit.time > seal && chmod a-w seal errors.json audit.time)
date -u --iso-8601=seconds
