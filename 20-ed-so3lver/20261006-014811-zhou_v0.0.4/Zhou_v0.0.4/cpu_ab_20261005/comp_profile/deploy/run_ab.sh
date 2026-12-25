#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=32
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export TUNING_EXCLUSIVE_PHYSICAL_CORES=256 AB_BUILD_NATIVE=1 AB_BUILD_BLAS=32
export AB_ACTION_GROUND=16 AB_ACTION_CURRENT=64 AB_ACTION_STRESS=32 AB_KK=1
unset AB_CROSSCHECK_ROOTS
"$PYTHON" "$ROOT/optimizer/audit_comp_candidate.py" "$ROOT/packages/baseline" "$ROOT/packages/candidate"
lscpu > "$ROOT/receipts/lscpu-${SLURM_JOB_ID}.txt"
stage() {
    local label=$1 variant=$2;shift 2
    python3 "$ROOT/deploy/monitor_resources.py" 330 "$ROOT/telemetry/job${SLURM_JOB_ID}-${label}" -- \
      python3 "$ROOT/deploy/launch_physical.py" 64 "$JULIA" --startup-file=no --project="$ROOT/env$variant" --threads=64 "$@"
}
export ZHOU_BLOCKS=s0_s0_L0,s0_s1_L1,s0_s0_L2 ZHOU_CHECK_H_RESIDUAL=1 SO5_SEG_CACHE_MIB=256
stage sourceN8 A "$ROOT/physics/run_so5_resume.jl" 8 0.9437 8 "$ROOT/inputs/N8" 2 1e-9
unset ZHOU_BLOCKS
for n in 8 10; do
    for run in A1 B1 B2 A2; do
        env=A;variant=baseline
        [[ "$run" == B* ]] && { env=B;variant=candidate; }
        unset AB_CROSSCHECK_ROOTS
        if [[ "$run" == A2 ]]; then
            export AB_CROSSCHECK_ROOTS="$ROOT/results/N$n/B1;$ROOT/results/N$n/B2"
        fi
        echo "BEGIN_CASE N=$n run=$run variant=$variant UTC=$(date -u +%FT%TZ)"
        stage "N${n}-${run}" "$env" "$ROOT/code/physical_ab.jl" "$n" "$ROOT/inputs/N$n" "$ROOT/results/N$n/$run" "$ROOT/physics" "$variant" 64
    done
    unset AB_CROSSCHECK_ROOTS
    "$PYTHON" "$ROOT/code/compare_ab.py" "$ROOT/results/N$n/A1" "$ROOT/results/N$n/B1" "$ROOT/results/N$n/B2" "$ROOT/results/N$n/A2" "$ROOT/results/N$n/independent_comparison.json"
    echo "N${n}_ABBA_GATE_PASS UTC=$(date -u +%FT%TZ)"
done
echo "N8_N10_CPU_AB_COMPLETE UTC=$(date -u +%FT%TZ)"
