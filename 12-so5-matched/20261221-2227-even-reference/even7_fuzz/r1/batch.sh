#!/bin/bash
set -euo pipefail
umask 077
lock=$1
n=$2
test "$(sha256sum source.lock | cut -d' ' -f1)" = "$lock"
sha256sum -c source.lock >/dev/null
test "$SLURM_CPUS_PER_TASK" = 4
case "$(hostname -s)" in
    epyc7j13-256-[012]) ;;
    *) exit 2 ;;
esac
case "$n" in
    5) parent=none; unified=none ;;
    7)
        parent=$3
        unified=$4
        [[ "$parent" =~ ^[0-9]+$ && "$unified" =~ ^[a-f0-9]{64}$ ]]
        test "$unified" = "$(sha256sum even_plan.json | cut -c1-64)"
        test "$unified" = "$(sha256sum ../../even_plan.json | cut -c1-64)"
        (cd "$parent"; test -f success; grep -qx "n=5" host.txt
         grep -qx "lock=$lock" host.txt; grep -q "JobState=COMPLETED" scheduler.txt
         grep -q "ExitCode=0:0" scheduler.txt; grep -q '"gate_pass": true' comparison.json
         sha256sum -c audit.sha256 >/dev/null; sha256sum -c sealed.sha256 >/dev/null)
        ;;
    *) exit 2 ;;
esac
J=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/fuzzified
mkdir "$SLURM_JOB_ID"
cd "$SLURM_JOB_ID"
mkdir depot tmp
date -u +%FT%TZ > host.txt
hostname >> host.txt
grep -E '^(MemAvailable|MemFree)' /proc/meminfo >> host.txt
grep '^Cpus_allowed_list' /proc/self/status >> host.txt
printf 'job_id=%s\nlock=%s\nn=%s\nparent=%s\nunified=%s\n' "$SLURM_JOB_ID" "$lock" "$n" "$parent" "$unified" >> host.txt
export JULIA_DEPOT_PATH="$PWD/depot:$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0 TMPDIR="$PWD/tmp"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=4 BLIS_NUM_THREADS=1
python3 -B ../timed.py solve.time.json "$J/runtime/julia-1.11.7/bin/julia" \
    --startup-file=no --history-file=no --compiled-modules=no --threads=1 \
    --project="$J/project-r4" ../low.jl "$n" > solver.log 2>&1
grep -qx "both_starts_sealed" progress.status
sha256sum *.sealed.* > sealed.sha256
chmod a-w *.sealed.* sealed.sha256
sha256sum -c sealed.sha256 >/dev/null
extra=()
if test "$n" = 5; then
    python3 -B ../check.py > verification.log 2>&1
    extra=(comparison.json)
fi
sha256sum -c sealed.sha256 >/dev/null
sha256sum host.txt metrics.txt solve.time.json progress.status sealed.sha256 "${extra[@]}" > audit.sha256
sha256sum -c audit.sha256 >/dev/null
touch success
