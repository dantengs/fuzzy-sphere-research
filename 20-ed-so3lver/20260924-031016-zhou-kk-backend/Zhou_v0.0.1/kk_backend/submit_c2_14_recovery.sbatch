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
#SBATCH --time=08:00:00
#SBATCH --job-name=ZhouKKC214
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/c214-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/c214-%j.err
set -euo pipefail
BASE=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924
PKG=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/FuzzifiED.jl
SPECTRUM=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/checkpoints/n10_g0p9437_k32
SCALAR=$BASE/n10_pilot_phase
PARTIAL=$BASE/n10_spin2_partial
L3=$BASE/n10_spin2_l3_projected
L2_SELECTION=/nfs/work/researcher/Zhou_v0.0.3_kk_l2_s11_20260924/results/L2_C2_14_SELECTION_20260924.tsv
OUTPUT=$BASE/n10_c2_14_recovery
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=1
test -f "$OUTPUT/s0_s0.ckpt/payload.jls"
test -f "$L3/summary.ckpt/payload.jls"
test -f "$L2_SELECTION"
test ! -e "$OUTPUT/s1_s1.ckpt"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$BASE/recover_c2_14_11.jl" "$L2_SELECTION"
/usr/bin/time -v -o "$BASE/c214-${SLURM_JOB_ID}.time" \
  "$JULIA" --startup-file=no --project="$PKG" --threads=64 \
  "$BASE/recover_c2_14_11.jl" "$SPECTRUM" "$SCALAR" "$PARTIAL" \
  "$L3" "$L2_SELECTION" "$OUTPUT"
echo "UTC_END=$(date -u +%FT%TZ)"
