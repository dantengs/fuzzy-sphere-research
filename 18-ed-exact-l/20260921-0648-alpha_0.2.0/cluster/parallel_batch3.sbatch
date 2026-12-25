#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --time=08:00:00
set -euo pipefail
DEPLOY=$1
OUT=$2
REF=$3
mkdir -p "$OUT"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
scontrol show job "$SLURM_JOB_ID" > "$OUT/job.txt"
# All physics checks precede the longer end-to-end benchmark.
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/physics_checks" --cpus 16 -- "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads=16 --gcthreads=1 "$DEPLOY/experiments/check_assembly_parallel.jl" 8 "$OUT/physics_checks" "$REF"
for P in 1 2 4 8 16; do
    srun --cpus-per-task="$P" --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/kernels_c$P" --cpus "$P" -- "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$P" --gcthreads=1 "$DEPLOY/experiments/parallel_batch3.jl" 8 "$OUT/kernels_c$P"
done
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/pipeline_telemetry" --cpus 16 -- "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads=16 --gcthreads=1 "$DEPLOY/experiments/n8_pipeline.jl" dqcp 8 "$OUT/physics" -0.8904
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/full_residual_telemetry" --cpus 16 -- "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads=16 --gcthreads=1 "$DEPLOY/experiments/memory_final_full_residuals.jl" "$DEPLOY" 8 -0.8904 "$OUT/physics" "$OUT/full_residuals.toml"
printf 'complete\n' > "$OUT/COMPLETE"
