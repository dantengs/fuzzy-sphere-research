#!/bin/bash
#SBATCH --job-name=dqcp_n11_sec
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=48:00:00
#SBATCH --partition=normal

set -e
DEPLOY="/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/gemini_n2b"
N=${1:-11}
TWO_L=${2:-0}
Q1=${3:-0}
Q2=${4:-0}
CASIMIR=${5:-0.0}
OUT=${6:-"/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/dqcp_n11_sec_${TWO_L}_${Q1}_${Q2}"}
NEV=${7:-6}
U1=${8:-1.0}
V1=${9:--0.8717}

mkdir -p "$OUT"
exec > "$OUT/slurm-$SLURM_JOB_ID.out" 2> "$OUT/slurm-$SLURM_JOB_ID.err"

export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=96

JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
MEASURE="$DEPLOY/cluster/measure.py"

python3 "$MEASURE" --output "$OUT" --cpus 96 --bind-physical -- \
  "$JULIA" --project="$DEPLOY" --threads=96 "$DEPLOY/experiments/run_dqcp_sector.jl" "$N" "$TWO_L" "$Q1" "$Q2" "$U1" "$V1" "$OUT" "$NEV" "$CASIMIR"