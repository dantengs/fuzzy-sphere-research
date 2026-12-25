#!/bin/bash
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_vector_n5_20261221
mode=$1
stage=$2
attempt=$3
test "$SLURM_CPUS_PER_TASK" = 1
test "$mode" = ed
case "$SLURMD_NODENAME" in epyc9755-*) ;; *) exit 3 ;; esac
case "$stage" in check|0.5|1|2) ;; *) exit 3 ;; esac
sha256sum -c --quiet "$attempt/launch.sha256" ed/d138b4d.sha256 ed/runtime.manifest
printf '%s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME" "$mode" "$stage" "$attempt" > "$attempt/identity.txt"
date -Ins >> "$attempt/identity.txt"
cd ed/source/d138b4d
J=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/fuzzified
exec "$J/runtime/julia-1.11.7/bin/julia" --startup-file=no --history-file=no --compiled-modules=no --threads=1 --project="$J/project-r4" vector.jl "$attempt/data" d138b4d0245e42770053b0930b866b59e44241ef "$stage"
