#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --mem=300G
#SBATCH --time=2-00:00:00
#SBATCH --job-name=XYmiss_fullQ_N10_11
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Missing_20261017/logs/fullQ_N10_11-%A_%a.out
#SBATCH --array=10-11%1
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
R=/nfs/work/researcher/Tcc_XY_Missing_20261017
source "$B/env.sh"
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")"
test "$TCC_GIT_COMMIT" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
cd "$R"
sha256sum -c locked_inputs.sha256
export TCC_XY_TCC_SOURCE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export TCC_XY_WORKERS=64
export OPENBLAS_NUM_THREADS=1
N=$SLURM_ARRAY_TASK_ID
exec 9>"$R/fullQ_N${N}.lock"
flock -n 9 || exit 23
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$R/code/xy_full_sources.jl" --self-test
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 \
  "$R/code/xy_full_sources.jl" "$R/inputs/N${N}/coverage_run.toml" "$R/fullQ" "$R/inputs/N${N}/parity_kk.csv" 4
python3 "$R/code/verify_full_sources.py" "$R/fullQ/N${N}/xy_blocks_raw.csv" "$R/inputs/N${N}/xy_blocks_raw.csv"
sha256sum -c locked_inputs.sha256
echo "XY_FULLQ_ALL_PASS N=$N job=$SLURM_JOB_ID"
