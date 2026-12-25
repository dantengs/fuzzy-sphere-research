#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --mem=300G
#SBATCH --time=5-00:00:00
#SBATCH --job-name=XYhalf_N11_KK3_256c
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Missing_20261017/resource_changes/N11_L4raw_KK3_256c_20261020/logs/resume-%j.out
set -euo pipefail
R=/nfs/work/researcher/Tcc_XY_Missing_20261017
P=/nfs/work/researcher/Tcc_XY_Missing_20261017/resource_changes/N11_L4raw_KK3_256c_20261020
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
cd "$R"
sha256sum -c locked_stageB.sha256
cd "$P"
sha256sum -c resume.sha256
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=256
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8 XY_MAX_KK_L=3
export XY_WINDOW_IMPORT_MANIFEST="$P/window_import_manifest.toml"
exec 9>"$R/stageB_half_N11.lock"
flock -n 9 || exit 23
python3 "$P/bind_physical.py" "$P/affinity-${SLURM_JOB_ID}.json" "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=256 \
 "$P/xy_half_resume.jl" "$R/inputs/N11/coverage_run.toml" "$P/output" "$B/results/ope3_20261012/N11" half 384
python3 "$R/code/verify_stageB.py" "$P/output"
sha256sum -c resume.sha256
echo RESUME_256C_ALL_PASS
