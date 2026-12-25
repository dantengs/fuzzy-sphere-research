#!/bin/bash
set -euo pipefail
umask 077
test "$(sha256sum source.lock | cut -d' ' -f1)" = "$1"
sha256sum -c source.lock >/dev/null
J=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/fuzzified
mkdir "$SLURM_JOB_ID"
cd "$SLURM_JOB_ID"
mkdir depot tmp
date -u +%FT%TZ > host.txt
hostname >> host.txt
grep -E '^(MemAvailable|MemFree)' /proc/meminfo >> host.txt
grep '^Cpus_allowed_list' /proc/self/status >> host.txt
printf 'job_id=%s\nlock=%s\n' "$SLURM_JOB_ID" "$1" >> host.txt
export JULIA_DEPOT_PATH="$PWD/depot:$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0 TMPDIR="$PWD/tmp"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
exe=("$J/runtime/julia-1.11.7/bin/julia" --startup-file=no --history-file=no
     --compiled-modules=no --threads=1 --project="$J/project-r4" ../low.jl)
python3 ../timed.py cold.time.json "${exe[@]}" cold >cold.log 2>&1
test -e cold.pass
python3 ../warm_timer.py "${exe[@]}" warm >warm.log 2>&1
test -e warm.pass
sha256sum *.sealed.json > sealed.sha256
chmod a-w *.sealed.json sealed.sha256
sha256sum -c sealed.sha256 > /dev/null
python3 -B ../check.py >verification.log 2>&1
sha256sum -c sealed.sha256 > /dev/null
sha256sum host.txt *.metrics *.time.json *.pass comparison.json sealed.sha256 > audit.sha256
sha256sum -c audit.sha256 > /dev/null
touch success
