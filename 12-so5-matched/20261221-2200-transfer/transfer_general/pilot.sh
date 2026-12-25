#!/bin/bash
# Prepared only. Submit once after the independent release, never as part of N5 validation.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
base=$root/transfer_general
run=$base/pilot1
test "$SLURM_CPUS_PER_TASK" = 256
test "$SLURM_JOB_NUM_NODES" = 1
test ! -e "$run/results.json"
case "$(hostname -s)" in example-node-384-[234]) ;; *) exit 2;; esac
sha256sum --quiet -c "$run/inputs.sha256"
sha256sum --quiet -c "$base/e1/build_inputs.sha256"
(cd "$base/e1/src" && sha256sum --quiet -c ../build.lock)
(cd "$base/e1/match" && sha256sum --quiet -c seal)
jq -e '.passed == true' "$base/e1/match/flags.json" >/dev/null
export PYTHONPATH="$base/e1/src:$root/p03"
export OMP_NUM_THREADS=256 OMP_DYNAMIC=false OMP_PLACES=cores OMP_PROC_BIND=spread
hostname
date -u --iso-8601=seconds
srun --nodes=1 --ntasks=1 --cpus-per-task=256 --cpu-bind=cores \
    "$py" -B "$run/src/pilot.py" "$run/results.json"
(cd "$run" && sha256sum results.json > seal && chmod a-w seal results.json)
date -u --iso-8601=seconds
