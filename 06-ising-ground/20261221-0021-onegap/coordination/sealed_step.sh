#!/bin/bash
# One explicitly selected step. Invoke from one_task.sbatch, no automatic progression.
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_onegap_n5_20261221
root=$PWD
py=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python
mode=$1
stage=$2
attempt=$3
test "$SLURM_CPUS_PER_TASK" = 1
case "$SLURMD_NODENAME" in epyc9755-*) ;; *) exit 3 ;; esac
sha256sum -c --quiet "$attempt/launch.sha256"
printf '%s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME" "$mode" "$stage" "$attempt" > "$attempt/identity.txt"
date -Ins >> "$attempt/identity.txt"
if [ "$mode" = mc ]; then
    sha256sum -c --quiet mc/v1-source.sha256
    cd mc/source/38209b0
    "$py" -B -E -s -c 'import sys, numpy as np, scipy; print(sys.version, np.__version__, scipy.__version__); np.show_config(); assert sys.version_info[:3]==(3,9,25) and np.__version__=="2.0.2" and scipy.__version__=="1.13.1"' > "$attempt/runtime.txt"
    exec "$py" -B -E -s onegap.py "$stage" "$attempt/mc"
fi
test "$mode" = review
sha256sum -c --quiet review/v1-inputs.sha256
cmpfile=$root/review/compare_onegap-101fab7.py
if [ "$stage" = precheck ]; then
    "$py" -B -E -s review/check_compare_final.py "$cmpfile" 101fab7bccb4049e18e8022d9f38e4efa0e6f44dd976c7f600b7d1225d0f15fc > "$attempt/synthetic.log"
fi
exec "$py" -B -E -s "$cmpfile" --through "$stage" --inputs "$root/review/inputs" --precheck "$attempt/attest.json" --out "$attempt/report"
