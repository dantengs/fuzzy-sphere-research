#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=320G
#SBATCH --time=24:00:00
#SBATCH --job-name=ZhouN11HalfL1
#SBATCH --output=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/half-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/half-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
ROOT=/nfs/work/researcher/ZhouOPE_N11_phi_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
STAGE="${STAGE:?export STAGE=segments or block}"
mkdir -p "$ROOT/checkpoints/n11_half_weight11" "$ROOT/results"
exec 9>"$ROOT/checkpoints/n11_half_weight11/job-L1-parallel.lock"
flock -n 9 || { echo N11_HALF_BUSY; exit 1; }
echo "STAGE=$STAGE L=${ELL:-NA} NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$ROOT/scripts/n11_half_model.jl" "$ROOT/scripts/n11_half_runner.jl"
if [ "$STAGE" = block ]; then
  EXTRA="${ELL:?block stage needs ELL}"
else
  EXTRA=""
fi
/usr/bin/time -f 'HALF_COST wall_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S' \
  "$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=64 \
  "$ROOT/scripts/n11_half_runner.jl" "$STAGE" \
  "$ROOT/checkpoints/n11_half_weight11" "$SOURCE" 64 ${EXTRA:+$EXTRA}
echo "HALF_STAGE_COMPLETE $STAGE L=${ELL:-NA}"
