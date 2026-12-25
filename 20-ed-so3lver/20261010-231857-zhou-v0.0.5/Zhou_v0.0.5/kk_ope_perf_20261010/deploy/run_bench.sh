#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_KKOPE_Perf_20261010/deploy/environment.sh
label=${1:?node label required}
OUT=$ROOT/results/$label
mkdir -p "$OUT"
trial() {
    local n=$1 tag=$2 mode=$3 native=$4 blas=$5 action=$6
    OPENBLAS_NUM_THREADS="$blas" "$PYTHON" "$ROOT/deploy/balanced_affinity.py" 64 \
      "$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=64 \
      "$ROOT/benchmark/kk_share_bench.jl" "$n" "$BENCH_INPUTS/N$n" "$OUT/N$n/$tag" \
      "$REFERENCE_CODE" "$mode" 64 "$native" "$blas" "$action" 3 \
      > "$OUT/N$n/$tag.log" 2>&1
}
export OPENBLAS_NUM_THREADS=1
for n in 8 10; do
    mkdir -p "$OUT/N$n"
    trial "$n" A1 baseline 8 64 64
    trial "$n" B1 shared 8 64 64
    trial "$n" B2 shared 8 64 64
    trial "$n" A2 baseline 8 64 64
    "$PYTHON" "$ROOT/benchmark/compare_share.py" "$OUT/N$n/A1" "$OUT/N$n/B1" \
      "$OUT/N$n/B2" "$OUT/N$n/A2" "$OUT/N$n/ABBA.json"
done
policy_paths=()
for policy in 4_32 8_32 16_32 32_32 64_32 8_1 8_16; do
    native=${policy%_*}; blas=${policy#*_}
    trial 10 "policy_$policy" shared "$native" "$blas" 64
    policy_paths+=("$OUT/N10/policy_$policy")
done
"$PYTHON" "$ROOT/deploy/compare_policies.py" "$OUT/N10/B1" "$OUT/N10/thread_policies.json" "${policy_paths[@]}"
echo "SMALL_SCALE_KK_OPE_BENCHMARK_COMPLETE $label"
