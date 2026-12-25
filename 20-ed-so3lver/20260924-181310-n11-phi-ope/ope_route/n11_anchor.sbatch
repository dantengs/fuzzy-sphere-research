#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=160G
#SBATCH --time=08:00:00
#SBATCH --job-name=ZhouN11Anchor
#SBATCH --output=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/anchor-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/anchor-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
ROOT=/nfs/work/researcher/ZhouOPE_N11_phi_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
echo "RANK=${RANK:?export RANK=0 or 2} NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$ROOT/scripts/n11_anchor_probe.jl"
/usr/bin/time -f 'ANCHOR_COST wall_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S' \
  "$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=32 \
  "$ROOT/scripts/n11_anchor_probe.jl" \
  "$SOURCE/checkpoints/n11_gstar_k40" "$ROOT/results/n11_density_anchor" "$RANK" 32
echo "ANCHOR_COMPLETE rank=$RANK"
