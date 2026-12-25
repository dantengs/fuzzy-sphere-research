#!/bin/bash
# N=10 L=0 smoke variant with --heap-size-hint=300G: verify that capping the GC
# lag keeps peak RSS within an epyc9755 node (376 GiB) and measure the
# assembly-time cost of aggressive collection. Same measurement as n10_smoke.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=0
#SBATCH --time=04:00:00
set -euo pipefail
DEPLOY=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/round2_20260915
OUT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/n10_smoke_hint300_20260915/o5
DATASET=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/n10_smoke_20260915/o5/dataset.jls
mkdir -p $OUT
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=$DEPLOY/depot JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
export BENCH_REPEATS=1
{ date -u; hostname; scontrol show job "$SLURM_JOB_ID"; } > $OUT/node.txt
srun --exact --ntasks=1 --cpus-per-task=64 --cpu-bind=cores python3 $DEPLOY/cluster/measure.py --bind-physical --output $OUT/run_64 --cpus 64 -- $JULIA --startup-file=no --compiled-modules=no --threads=64 --gcthreads=1 --heap-size-hint=300G --project=$DEPLOY $DEPLOY/experiments/single_job_bench.jl run o5 10 $DATASET $OUT/run_64 run_64 scalar mgs > $OUT/run_64.log 2>&1
date -u > $OUT/COMPLETE
