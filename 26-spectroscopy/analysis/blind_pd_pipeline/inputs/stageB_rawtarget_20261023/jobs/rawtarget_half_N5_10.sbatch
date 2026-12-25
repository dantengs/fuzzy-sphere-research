#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread
#SBATCH --mem=300G
#SBATCH --time=1-00:00:00
#SBATCH --job-name=rawtgt_half_N5_10
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Missing_20261017/rawtarget_20261022/logs/half_N5_10-%j.out
# Half-sector Stage B supplement: OPE edges onto the full raw windows (no eigen-solve), N = 5..10, sequential.
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; X=/nfs/work/researcher/Tcc_XY_Missing_20261017; R=$X/rawtarget_20261022
source "$B/env.sh"
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")" OPENBLAS_NUM_THREADS=1 XY_IMAGE_BYTES=16e9
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
test "$TCC_GIT_COMMIT" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
echo "JOB_START $(date -Is) $(hostname) script_sha=$(sha256sum $R/code/xy_half_rawtarget.jl | cut -c1-64)"
for N in 5 6 7 8 9 10; do
  O3="$B/results/ope3_20261016/N${N}"; [ "$N" = 10 ] && O3="$B/results/ope3_20261016/N10_L4"
  T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
  $T "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=128 "$R/code/xy_half_rawtarget.jl" \
     "$X/inputs/N${N}/coverage_run.toml" "$X/stageB/half/N${N}" "$O3" "$R/half/N${N}" half
  echo "N${N}_DONE $(date -Is)"
done
echo JOB_ALL_DONE $(date -Is)
