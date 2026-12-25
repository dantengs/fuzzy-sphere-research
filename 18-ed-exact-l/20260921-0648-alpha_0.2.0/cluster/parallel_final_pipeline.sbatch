#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --time=2-00:00:00
set -euo pipefail
DEPLOY=$1
OUT=$2
N=$3
V0=$4
REFERENCE=$5
mkdir -p "$OUT"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
scontrol show job "$SLURM_JOB_ID" > "$OUT/job.txt"
# N8 also closes the cache-regression correction and all five batch probes.
if [ "$N" = 8 ]; then
    "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" "$DEPLOY/experiments/parallel_cache_probe.jl" "$OUT/cache_probe.toml"
    srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/assembly_checks" --cpus "$SLURM_CPUS_PER_TASK" -- "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$DEPLOY/experiments/check_assembly_parallel.jl" 8 "$OUT/assembly_checks" /nfs/work/researcher/alpha_0.1.0_memory/m01/fixed/physics.jls
    for B in 1 2 3 4 5; do
        srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/batch$B" --cpus "$SLURM_CPUS_PER_TASK" -- "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$DEPLOY/experiments/parallel_batch$B.jl" 8 "$OUT/batch$B"
    done
fi
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/telemetry" --cpus "$SLURM_CPUS_PER_TASK" -- "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$DEPLOY/experiments/n8_pipeline.jl" dqcp "$N" "$OUT/physics" "$V0"
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/full_validation_telemetry" --cpus "$SLURM_CPUS_PER_TASK" -- "$JULIA" --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$DEPLOY/experiments/memory_final_full_residuals.jl" "$DEPLOY" "$N" "$V0" "$OUT/physics" "$OUT/full_residuals.toml"
"$JULIA" --startup-file=no --project="$DEPLOY" "$DEPLOY/experiments/compare_physical_invariants.jl" "$REFERENCE" "$OUT/physics" "$OUT/physical_comparison.toml"
printf 'complete\n' > "$OUT/COMPLETE"
