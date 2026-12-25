#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --job-name=ZhouAsmCapN6
#SBATCH --output=/nfs/work/researcher/zhou_stagecap_n6_20260923/n6-%j.out
#SBATCH --error=/nfs/work/researcher/zhou_stagecap_n6_20260923/n6-%j.err
set -euo pipefail

RUN_DIR=/nfs/work/researcher/zhou_stagecap_n6_20260923
PINNED=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED.jl
BOUNDED="$RUN_DIR/FuzzifiED_bounded_zero.jl"
COMBINED="$RUN_DIR/FuzzifiED_combined_zero.jl"
export JULIA_DEPOT_PATH="/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

# Pinned assembly uses Julia's full thread count. Keep that baseline at 16
# physical cores; the patched process has 64 Julia threads but requests at
# most 16 assembly tasks, to verify the explicit cap without running 64 tasks.
/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$PINNED" --threads=16 \
  "$RUN_DIR/check_comp_operator_assembly_cap.jl" pinned \
  "$RUN_DIR/so5_n6_basis.bin" "$RUN_DIR/pinned_zero.toml" 1,4,16

/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$BOUNDED" --threads=64 \
  "$RUN_DIR/check_comp_operator_assembly_cap.jl" bounded \
  "$RUN_DIR/so5_n6_basis.bin" "$RUN_DIR/bounded_zero.toml" 1,4,16

/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$COMBINED" --threads=64 \
  "$RUN_DIR/check_comp_operator_assembly_cap.jl" combined \
  "$RUN_DIR/so5_n6_basis.bin" "$RUN_DIR/combined_zero.toml" 1,4,16

/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$PINNED" --threads=16 \
  "$RUN_DIR/check_comp_operator_assembly_edges.jl" pinned \
  "$RUN_DIR/so5_n6_basis.bin" "$RUN_DIR/edge_pinned_zero.toml" 4

/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$COMBINED" --threads=64 \
  "$RUN_DIR/check_comp_operator_assembly_edges.jl" combined \
  "$RUN_DIR/so5_n6_basis.bin" "$RUN_DIR/edge_combined_zero.toml" 4
