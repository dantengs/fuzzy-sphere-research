#!/bin/bash
#SBATCH --job-name=exactl-astra-check
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --exclude=example-node-384-0
#SBATCH --output=check-%j.out
#SBATCH --error=check-%j.err
set -euo pipefail
DEPLOY=$(realpath -e "$1")
OUT=$(realpath -m "$2")/check_${SLURM_JOB_ID}
mkdir -p "$OUT"
export JULIA_DEPOT_PATH=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-astra-impl1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
"$JULIA" --startup-file=no --threads=4 --project="$DEPLOY" -e 'using Pkg; cd(dirname(Base.active_project())); Pkg.offline(true); Pkg.develop([Pkg.PackageSpec(path=joinpath("vendor",p)) for p in ("KrylovKit.jl-0.10.4","VectorInterface.jl-0.6.0","PackageExtensionCompat.jl-1.0.2")]); Pkg.instantiate(;update_registry=false)'
srun --exact --ntasks=1 --cpus-per-task=4 --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --cpus 4 --output "$OUT/telemetry" -- "$JULIA" --startup-file=no --compiled-modules=no --threads=4 --gcthreads=1 --project="$DEPLOY" "$DEPLOY/experiments/exact_l_targeted_tests.jl"
