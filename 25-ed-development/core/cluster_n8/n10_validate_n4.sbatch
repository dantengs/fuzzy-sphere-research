#!/bin/bash
# N=4 orchestration validation for experiments/n10_stages.jl: runs all four
# sector stages CONCURRENTLY (they rendezvous through the anchor files) then
# the analysis stage, in one small job. Exercises anchor handoff, operator
# checkpoints, window saves and the full analysis tail on tiny sectors.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=0
#SBATCH --time=01:00:00
set -euo pipefail
DEPLOY=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/round2_20260915
OUT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/n10_stages_validation_n4
rm -rf "$OUT"
mkdir -p $OUT
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=$DEPLOY/depot JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
{ date -u; hostname; } > $OUT/node.txt
pids=()
for SECTOR in scalar stress descendant vector; do
  mkdir -p $OUT/telemetry/$SECTOR
  srun --exact --ntasks=1 --cpus-per-task=2 --cpu-bind=cores python3 $DEPLOY/cluster/measure.py --bind-physical --output $OUT/telemetry/$SECTOR --cpus 2 -- $JULIA --startup-file=no --compiled-modules=no --threads=2 --gcthreads=1 --project=$DEPLOY $DEPLOY/experiments/n10_stages.jl sector o5 4 $SECTOR $OUT > $OUT/telemetry/$SECTOR.log 2>&1 &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
mkdir -p $OUT/telemetry/analysis
srun --exact --ntasks=1 --cpus-per-task=8 --cpu-bind=cores python3 $DEPLOY/cluster/measure.py --bind-physical --output $OUT/telemetry/analysis --cpus 8 -- $JULIA --startup-file=no --compiled-modules=no --threads=8 --gcthreads=1 --project=$DEPLOY $DEPLOY/experiments/n10_stages.jl analysis o5 4 $OUT > $OUT/telemetry/analysis.log 2>&1
date -u > $OUT/COMPLETE
