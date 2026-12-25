#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouKKFinalValidate
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/finalvalidate-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/finalvalidate-%j.err
set -euo pipefail
BASE=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924
PKG=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/FuzzifiED.jl
SPECTRUM=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/checkpoints/n10_g0p9437_k32
L2SEL=/nfs/work/researcher/Zhou_v0.0.3_kk_l2_s11_20260924/results/L2_C2_14_SELECTION_20260924.tsv
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=1
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$BASE/validate_complete_l2.jl" "$BASE/n10_spin2_complete/summary.ckpt/payload.jls" "$L2SEL"
/usr/bin/time -v -o "$BASE/finalvalidate-${SLURM_JOB_ID}.time" \
  "$JULIA" --startup-file=no --project="$PKG" --threads=64 \
  "$BASE/validate_complete_l2.jl" "$BASE/n10_spin2_complete" \
  "$BASE/n10_spin2_l3_projected" "$BASE/n10_c2_14_recovery" \
  "$BASE/n10_pilot_phase" "$BASE/n10_spin2_partial" "$SPECTRUM" "$L2SEL"
echo "UTC_END=$(date -u +%FT%TZ)"
