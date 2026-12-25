#!/usr/bin/env bash
#SBATCH --job-name=dqcp_vu_lowN
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --array=0-14%2
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_vu_lowN_%A_%a.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_vu_lowN_%A_%a.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
shared_runtime=/nfs/node2/ssd/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
result_root="$job_root/results/vu_lowN_holdout"

nms=(6 7 8)
centers=(0.8617 0.8717 0.8904)
offsets=(-0.0300 -0.0150 0.0000 0.0150 0.0300)
size_index=$((SLURM_ARRAY_TASK_ID / 5))
offset_index=$((SLURM_ARRAY_TASK_ID % 5))
nm="${nms[$size_index]}"
center="${centers[$size_index]}"
offset="${offsets[$offset_index]}"
vu="$(awk -v center="$center" -v offset="$offset" 'BEGIN {printf "%.4f", center+offset}')"
tag="$(printf '%s' "$vu" | tr '.' 'p')"
outdir="$result_root/nm${nm}/vu_${tag}"

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores

mkdir -p "$outdir"
echo "array_job=$SLURM_ARRAY_JOB_ID task=$SLURM_ARRAY_TASK_ID node=$(hostname)"
echo "N_orb=$nm paper_center=$center offset=$offset V/U=$vu states_per_sector=50"

"$julia_bin" \
  --threads=1 \
  --startup-file=no \
  --project="$project_dir" \
  "$project_dir/src/so5_dqcp_spectrum.jl" \
  --nm="$nm" \
  --states=50 \
  --u0=1.0 \
  --v0="-$vu" \
  --calibrate=current \
  --num-th="$SLURM_CPUS_PER_TASK" \
  --eig-tol=1e-9 \
  --ncv=110 \
  --out="$outdir/spectrum.csv"
