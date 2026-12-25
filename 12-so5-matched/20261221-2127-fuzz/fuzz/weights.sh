#!/bin/bash
set -euo pipefail
umask 077
test "$(sha256sum source.lock | cut -c1-64)" = 5d4a7a28f9033c666ed924494815ceca22925d231cbcc5736b10a283a528918c
test "$(sha256sum weights.lock | cut -c1-64)" = "$1"
sha256sum -c source.lock >/dev/null
sha256sum -c weights.lock >/dev/null
test -e 43178/success
test -e 43179/success
mkdir "$SLURM_JOB_ID"
cd "$SLURM_JOB_ID"
mkdir depot tmp
J=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/fuzzified
export JULIA_DEPOT_PATH="$PWD/depot:$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0 TMPDIR="$PWD/tmp"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
python3 ../timed.py weights.time.json "$J/runtime/julia-1.11.7/bin/julia" --startup-file=no \
    --history-file=no --compiled-modules=no --threads=1 --project="$J/project-r4" ../verify_weights.jl >check.log 2>&1
python3 - <<'PY'
import json
with open('../43179/cold.sealed.json') as stream:
    report = json.load(stream)
with open('multiplicities.metrics', 'x') as stream:
    for name in ['S_mult_M0_q00', 'J_mult_M0_q00']:
        print(name, '=', report[name], sep='', file=stream)
PY
sha256sum *.metrics *.configs *.time.json > audit.sha256
sha256sum -c audit.sha256 > /dev/null
touch success
