#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --job-name=ZhouOPEGates
#SBATCH --output=/nfs/work/researcher/ZhouOPE_v003_20260924/results/gates-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_v003_20260924/results/gates-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
ROOT=/nfs/work/researcher/ZhouOPE_v003_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export ZHOU_CHECK_H_RESIDUAL=1
export SO5_SEG_CACHE_MIB=256
cd "$ROOT"
echo "NODE=$(hostname) JOB=$SLURM_JOB_ID"
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
  "$SOURCE/scripts/run_so5_resume.jl" 4 0.9437 24 "$ROOT/checkpoints/n4" 2 1e-8
ZHOU_BLOCKS=s0_s0_L0,s0_s0_L2 \
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
  "$SOURCE/scripts/run_so5_resume.jl" 6 0.9437 24 "$ROOT/checkpoints/n6" 2 1e-8
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
  "$ROOT/scripts/ope_density_probe.jl" 4 "$ROOT/checkpoints/n4" "$ROOT/results/n4" s0_s0 0 8
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
  "$ROOT/scripts/ope_density_probe.jl" 4 "$ROOT/checkpoints/n4" "$ROOT/results/n4" s0_s0 2 8
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
  "$ROOT/scripts/ope_density_probe.jl" 6 "$ROOT/checkpoints/n6" "$ROOT/results/n6" s0_s0 0 8
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
  "$ROOT/scripts/ope_density_probe.jl" 6 "$ROOT/checkpoints/n6" "$ROOT/results/n6" s0_s0 2 8
echo GATES_COMPLETE
