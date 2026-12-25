#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --job-name=ZhouAsmEdge
#SBATCH --output=/nfs/work/researcher/zhou_stagecap_n6_20260923/edge-%j.out
#SBATCH --error=/nfs/work/researcher/zhou_stagecap_n6_20260923/edge-%j.err
set -euo pipefail

RUN_DIR=/nfs/work/researcher/zhou_stagecap_n6_20260923
PINNED=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED.jl
COMBINED="$RUN_DIR/FuzzifiED_combined.jl"
export JULIA_DEPOT_PATH="/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$PINNED" --threads=4 \
  "$RUN_DIR/check_comp_operator_assembly_edges.jl" pinned \
  "$RUN_DIR/so5_n6_basis.bin" "$RUN_DIR/edge_pinned.toml" 4

/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$COMBINED" --threads=64 \
  "$RUN_DIR/check_comp_operator_assembly_edges.jl" combined \
  "$RUN_DIR/so5_n6_basis.bin" "$RUN_DIR/edge_combined.toml" 4
