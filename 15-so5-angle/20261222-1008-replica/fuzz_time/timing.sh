#!/bin/bash
set -euo pipefail
umask 077
old=/nfs/work/researcher/so5_n5_match_20261221/fuzz/r1
J=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/fuzzified
id=$SLURM_JOB_ID
test "$SLURM_JOB_NODELIST" = example-node-384-2
test "$SLURM_CPUS_PER_TASK" = 1
test "$(sha256sum timing.lock | cut -c1-64)" = "$2"
sha256sum --check --status timing.lock
sha256sum --check --status source.lock
(cd "$old/43179" && test -f success && sha256sum --check --status audit.sha256)
case "$1" in
  preflight)
    mkdir "preflight-$id"
    cd "preflight-$id"
    mkdir depot tmp
    export JULIA_DEPOT_PATH="$PWD/depot:$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib
    export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0 TMPDIR="$PWD/tmp"
    export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
    date -u +%FT%TZ > host.txt
    hostname >> host.txt
    grep -m1 '^model name' /proc/cpuinfo >> host.txt
    grep '^Cpus_allowed_list' /proc/self/status >> host.txt
    python3 ../timed.py load.json "$J/runtime/julia-1.11.7/bin/julia" \
      --startup-file=no --history-file=no --compiled-modules=no --threads=1 --project="$J/project-r4" \
      -e 'using FuzzifiED, LinearAlgebra, Libdl
          BLAS.set_num_threads(1)
          FuzzifiED.NumThreads = 1
          @assert pkgversion(FuzzifiED) == v"2.0.1" && VERSION == v"1.11.7"
          @assert Threads.nthreads() == BLAS.get_num_threads() == 1
          Libdl.dlopen(FuzzifiED.Libpath)
          println(FuzzifiED.Libpath, " ", BLAS.get_config())' > library.txt
    python3 ../warm_timer.py python3 -c 'import time,pathlib; pathlib.Path("begin.warm").touch(); time.sleep(0.12); pathlib.Path("end.warm").touch()'
    printf '%s\n' "$2" > timing.digest
    sha256sum host.txt library.txt load.json warm.time.json timing.digest > audit.sha256
    sha256sum --check --status audit.sha256
    touch success
    ;;
  measure)
    (cd "preflight-$3" && test -f success && grep -qx "$2" timing.digest && sha256sum --check --status audit.sha256)
    bash batch.sh measure "$(sha256sum source.lock | cut -c1-64)" ../../so5_n5_match_20261221/fuzz/r1/43178
    (cd "$id" && test -f success && sha256sum --check --status audit.sha256)
    python3 -B verify.py "$old/43179" "$id" > "$id/match.json"
    (cd "$id" && sha256sum audit.sha256 match.json > timing.sha256 && touch timing.pass)
    ;;
  *) exit 2 ;;
esac
