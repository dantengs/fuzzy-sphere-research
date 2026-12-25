#!/bin/bash
# xeon8474c-512-1 version of the reviewed N11 C2=15/20 targeted KK package (2026-10-28).
# Differences from the EPYC9755 review version: 96 physical cores, 490G, explicit node, explicit srun CPU count, 24 h.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --hint=nomultithread
#SBATCH --nodelist=xeon8474c-512-1
#SBATCH --exclusive
#SBATCH --mem=490G
#SBATCH --time=24:00:00
#SBATCH --job-name=N11_C15C20_KK
#SBATCH --chdir=/nfs/work/researcher/review/N11_C15_C20_KK_xeon1_20261028
#SBATCH --output=/nfs/work/researcher/review/N11_C15_C20_KK_xeon1_20261028/slurm-%j.out
set -euo pipefail
umask 027
R=/nfs/work/researcher/review/N11_C15_C20_KK_xeon1_20261028
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
cd "$R"
sha256sum -c REVIEW_FILES.sha256
source "$B/env.sh"
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=96
export JULIA_PKG_PRECOMPILE_AUTO=0
test "${SLURM_CPUS_PER_TASK}" = 96
test "${SLURM_MEM_PER_NODE}" = 501760

# Isolated read-only inputs must already have been restored and hashed.
# This job never extracts the archive and never calls a solver.
python3 restore_inputs.py --require-restored
"$JULIA" --startup-file=no --threads=1 targeted_kk.jl --parse-only
"$JULIA" --startup-file=no --threads=1 targeted_kk.jl --self-test

mkdir -p "$R/results/N11"
exec 9>"$R/targeted_N11.lock"
flock -n 9 || { echo 'Another instance owns this targeted output'; exit 23; }
srun --ntasks=1 --cpus-per-task=96 --cpu-bind=cores --hint=nomultithread \
  python3 "$R/run_guarded.py" "$R/results/N11" -- \
  "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=96 \
  "$R/targeted_kk.jl" "$R/input_spec.toml" "$R/results/N11"
test -f "$R/results/N11/COMPLETE.toml"
sha256sum -c REVIEW_FILES.sha256
echo TARGETED_N11_JOB_ALL_PASS
