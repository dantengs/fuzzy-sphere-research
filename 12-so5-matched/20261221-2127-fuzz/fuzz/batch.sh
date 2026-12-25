#!/bin/bash
set -euo pipefail
umask 077
task=$1
lock=$2
test "$(sha256sum source.lock | cut -d' ' -f1)" = "$lock"
sha256sum -c source.lock > /dev/null
J=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/fuzzified
job=$SLURM_JOB_ID
mkdir "$job"
cd "$job"
date -u +%FT%TZ > host.txt
hostname >> host.txt
grep -E '^(MemAvailable|MemFree)' /proc/meminfo >> host.txt
grep '^Cpus_allowed_list' /proc/self/status >> host.txt
printf 'task=%s\njob_id=%s\nlock=%s\n' "$task" "$job" "$lock" >> host.txt
mkdir depot tmp
export JULIA_DEPOT_PATH="$PWD/depot:$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0 TMPDIR="$PWD/tmp"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
exe=("$J/runtime/julia-1.11.7/bin/julia" --startup-file=no --history-file=no
     --compiled-modules=no --threads=1 --project="$J/project-r4" ../solve.jl)
case "$task" in
    test)
        python3 ../timed.py small.time.json "${exe[@]}" test >test.log 2>&1
        test -e test.pass
        sha256sum small.metrics small.time.json test.pass host.txt > audit.sha256
        ;;
    measure)
        prev=$3
        (cd "../$prev" && test -e test.pass && grep -qx "lock=$lock" host.txt && sha256sum -c audit.sha256 >/dev/null)
        python3 ../timed.py cold.time.json "${exe[@]}" cold >cold.log 2>&1
        test -e cold.pass
        python3 ../warm_timer.py "${exe[@]}" warm >warm.log 2>&1
        test -e warm.pass
        cmp -s cold.sealed.json warm.sealed.json
        cmp -s cold.sealed.tsv warm.sealed.tsv
        sha256sum cold.sealed.* warm.sealed.* *.metrics *.time.json cold.pass warm.pass host.txt > audit.sha256
        ;;
    *) exit 2 ;;
esac
sha256sum -c audit.sha256 > /dev/null
touch success
