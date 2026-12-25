#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --job-name=XYmiss_stageB_N5
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Missing_20261017/logs/stageB_N5-%A_%a.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
R=/nfs/work/researcher/Tcc_XY_Missing_20261017
source "$B/env.sh"
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")"
test "$TCC_GIT_COMMIT" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
cd "$R"
sha256sum -c locked_stageB.sha256
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8
run_one() {
  local N="$1" sector="$2"
  local O3="$B/results/ope3_20261016/N${N}"
  if [ "$N" = 10 ]; then O3="$B/results/ope3_20261016/N10_L4"; fi
  if [ "$N" = 11 ]; then O3="$B/results/ope3_20261012/N11"; fi
  mkdir -p "$R/stageB/${sector}/N${N}"
  (
    flock -n 9 || exit 23
    /usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 \
      "$R/code/xy_half_extend.jl" "$R/inputs/N${N}/coverage_run.toml" "$R/stageB/${sector}/N${N}" "$O3" "$sector" 384
    python3 "$R/code/verify_stageB.py" "$R/stageB/${sector}/N${N}"
  ) 9>"$R/stageB_${sector}_N${N}.lock"
}
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=1 "$R/code/stageB_api_test.jl"
run_one 5 half
run_one 5 11

sha256sum -c locked_stageB.sha256
echo STAGEB_JOB_ALL_PASS
