#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --mem=150G
#SBATCH --nodelist=example-node-384-3
#SBATCH --time=1-00:00:00
#SBATCH --job-name=Tcc_xy_N10_20261017
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Final_20261017/logs/N10-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
R=/nfs/work/researcher/Tcc_XY_Final_20261017
source "$B/env.sh"
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")"
test "$TCC_GIT_COMMIT" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
cd "$R"
sha256sum -c locked_inputs.sha256
exec 9>"$R/N10.lock"
flock -n 9 || { echo 'N10 extraction already locked'; exit 23; }
test ! -f "$R/N10/acceptance.json" || { echo 'Accepted output already exists'; exit 24; }
echo "N10_XY_START job=$SLURM_JOB_ID $(date -Is)"
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 \
  "$R/code/xy_blocks.jl" \
  "$B/results/supp_v027_20261016/N10/coverage_run.toml" \
  "$R/N10" "$B/results/ope3_20261012/N10" 4
sha256sum -c locked_inputs.sha256
python3 "$R/code/verify_extract.py" "$R/N10/xy_blocks_raw.csv" "$R/N10/acceptance.json"
echo "N10_XY_ALL_PASS $(date -Is)"
