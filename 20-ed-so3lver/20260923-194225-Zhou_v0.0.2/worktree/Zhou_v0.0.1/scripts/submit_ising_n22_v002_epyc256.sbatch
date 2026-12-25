#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=2-00:00:00
#SBATCH --job-name=ZhouV002N22
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.2_n22_20260923/results/n22-v002-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.2_n22_20260923/results/n22-v002-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.2_n22_20260923
PACKAGE="$ROOT/FuzzifiED_channel.jl"
SOURCE="$PACKAGE/src/so3lver/core/comp_operator.jl"
RUNNER="$ROOT/run_ising.jl"
EXPECTED_SOURCE=3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16
EXPECTED_RUNNER=314bed762a668414918d426e77aedab51a2640cf0553c2690242be777ab7e6fb
test "$(sha256sum "$SOURCE" | cut -d' ' -f1)" = "$EXPECTED_SOURCE"
test "$(sha256sum "$RUNNER" | cut -d' ' -f1)" = "$EXPECTED_RUNNER"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export ZHOU_BLAS_THREADS=16
export OMP_NUM_THREADS=1

echo "NODE=$(hostname) SLURM_JOB_ID=$SLURM_JOB_ID JULIA_THREADS=256"
echo "FuzzifiED comp_operator SHA256=$EXPECTED_SOURCE"
echo "Ising driver SHA256=$EXPECTED_RUNNER"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-unset}"
cd "$ROOT"
/usr/bin/time -v -o "$ROOT/results/n22-v002-rss-${SLURM_JOB_ID}.txt" \
  python3 "$ROOT/launch_physical_cores.py" \
  /cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$PACKAGE" --threads=256 \
  "$RUNNER" 22 3.16 10 particle_hole_even "$ROOT/results/n22_v002.toml"
