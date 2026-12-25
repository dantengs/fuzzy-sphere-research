#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --exclude=example-node-384-3,example-node-1536-0
#
# N=8 four-sector end-to-end check: full exact-L basis vs flavour-HW
# compressed basis (Phase 1c-b).
#
#   sbatch n8_compression_check.sbatch DEPLOY OUT MODE [HWROUTE] [OPROUTE] [SECTORS]
#     MODE    = full | compressed
#     HWROUTE = auto | dense | iter   (compressed only; auto -> iter at N=8)
#     OPROUTE = stream | materialize  (compressed only; stream = N1 default)
#     SECTORS = complete | windowed   (compressed only; complete = P1 default)
#
# Resource choice, from the campaign evidence:
#  * 64 threads. docs/analysis_128_256_regression_20260915.md plus the
#    sweet-spot retest (job 2441): O5 N=8 ED median at
#    1/8/16/32/64/128/256 cores = 0.466/0.187/0.162/0.172/0.148/1.194/6.245 s.
#    The minimum sits at 64 cores and 128/256 regress (8x / 42x), so production
#    caps there.
#  * 64 GiB. Measured N=8 peak RSS: 8.08 GiB for the complete four-sector
#    pipeline (job 2367, 8 cores) and 3.22 GiB at 64 cores for the
#    assembly+ED probe (docs/memory-extrapolation-20260915.md). 64 GiB is ~8x
#    the largest N=8 measurement and far below the 376 GiB EPYC nodes.
#  * 4 h. Historical N=8 four-sector run: 13978 s on 8 cores (job 2367);
#    the round-2 optimized path ran the same pipeline in 779 s at 32 cores.
#    The compressed mode adds one Chebyshev extraction per sector (N=9 scalar,
#    dim 75622, took 1282 s at 64 cores).
set -euo pipefail
DEPLOY=$1; OUT=$2; MODE=$3; ROUTE=${4:-auto}; OPS=${5:-stream}; SECT=${6:-}
mkdir -p "$OUT"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{ date -u; hostname; scontrol show job "$SLURM_JOB_ID"; } > "$OUT/node.txt" 2>&1 || true
ARGS=(o5 8 "$OUT" "$MODE" "$ROUTE" "$OPS")
[[ -n "$SECT" ]] && ARGS+=("$SECT")
python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT" --cpus 64 -- \
    "$JULIA" --startup-file=no --threads=64 --gcthreads=1 \
    --project="$DEPLOY" "$DEPLOY/experiments/n8_pipeline.jl" \
    "${ARGS[@]}" \
    > "$OUT/process.log" 2>&1
date -u > "$OUT/COMPLETE"
