#!/bin/bash
# REVIEW ONLY. Submit only after the user approves this exact package.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --exclusive
#SBATCH --mem=300G
#SBATCH --time=12:00:00
#SBATCH --job-name=N11_C15C20_KK
#SBATCH --chdir=/nfs/work/researcher/review/N11_C15_C20_KK_20261028
#SBATCH --output=/nfs/work/researcher/review/N11_C15_C20_KK_20261028/slurm-%j.out
set -euo pipefail
umask 027
R=/nfs/work/researcher/review/N11_C15_C20_KK_20261028
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
cd "$R"
sha256sum -c REVIEW_FILES.sha256
source "$B/env.sh"
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=256
export JULIA_PKG_PRECOMPILE_AUTO=0
test "${SLURM_CPUS_PER_TASK}" = 256
test "${SLURM_MEM_PER_NODE}" = 307200

# Isolated read-only inputs must already have been restored and hashed.
# This job never extracts the 725 GiB archive and never calls a solver.
python3 restore_inputs.py --require-restored
"$JULIA" --startup-file=no --threads=1 targeted_kk.jl --parse-only
"$JULIA" --startup-file=no --threads=1 targeted_kk.jl --self-test

mkdir -p "$R/results/N11"
exec 9>"$R/targeted_N11.lock"
flock -n 9 || { echo 'Another instance owns this targeted output'; exit 23; }
srun --cpu-bind=cores --hint=nomultithread \
  python3 "$R/run_guarded.py" "$R/results/N11" -- \
  "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=256 \
  "$R/targeted_kk.jl" "$R/input_spec.toml" "$R/results/N11"
test -f "$R/results/N11/COMPLETE.toml"
sha256sum -c REVIEW_FILES.sha256
echo TARGETED_N11_JOB_ALL_PASS
