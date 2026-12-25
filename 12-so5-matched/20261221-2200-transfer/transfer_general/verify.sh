#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
run=$root/transfer_general/e1
n=$1
case "$n" in 2|4|5) ;; *) exit 2;; esac
hostname
sha256sum --quiet -c "$run/verify_inputs.sha256"
sha256sum --quiet -c "$run/build_inputs.sha256"
sha256sum --quiet -c p03.sha256
(cd "$run/src" && sha256sum --quiet -c ../build.lock)
if [[ $n == 5 ]]; then
    (cd "$run/checks" && sha256sum --quiet -c 2.lock && sha256sum --quiet -c 4.lock)
fi
export PYTHONPATH="$root/p03"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=cores
"$py" -B "$root/p08/cluster/timed.py" "$run/logs/test$n.time" "$py" -B \
    "$run/src/verify.py" "$n" "$SLURM_CPUS_PER_TASK" "$run/checks/$n.json"
(cd "$run/checks" && sha256sum "$n.json" > "$n.lock" && chmod a-w "$n.json" "$n.lock")
