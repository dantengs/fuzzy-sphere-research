#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread
#SBATCH --exclusive --mem=350G
#SBATCH --constraint=epyc9755
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --job-name=N12_main_fullQ
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/n12_mainchain_fullq_review_20261028/fullq-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
P=$B/review/n12_mainchain_fullq_review_20261028
R=$B/results/supp_v0116_20261012/N12
PARITY=$B/results/parity_20261013/N12/parity_kk.csv
OUT=$B/results/fullQ_mainchain_20261028
python3 -B "$P/check_inputs.py" --run "$R" --config "$R/coverage_run.toml" \
 --parity "$PARITY" --summary "$B/results/parity_20261013/N12/parity_summary.toml"
bash "$P/check_node_is_clear.sh"
exec 9>"$P/fullq.writer.lock"
flock -n 9 || { echo FAIL_OTHER_WRITER; exit 1; }
test ! -e "$OUT/N12" || { echo FAIL_NEW_OUTPUT_REQUIRED; exit 1; }
test "$(sha256sum "$PARITY" | cut -d' ' -f1)" = "420729297e3d0720b54df8cb09069ddcc00843d8e89bc71bcde7ce4980182478"
test "$(sha256sum "$R/coverage_run.toml" | cut -d' ' -f1)" = "ae8089edcd561099c882e6cf0ca4f80edea38fc9283fdbc29f076b62783e9f0b"
test "$(sha256sum "$P/xy_full_sources_sectors.jl" | cut -d' ' -f1)" = "e561eb36763e758e34430b412f8ef267154ad05e429ce45197a2d0bde2d44fba"
source "$B/env.sh"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")"
test "$TCC_GIT_COMMIT" = "232da369f399e6ec09574dc5f1a67df1e6352a6a"
export TCC_XY_TCC_SOURCE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export TCC_EXPECTED_TREE_SHA='5da4202f25c0137fc4a98d9849ed3560fc7f104823c5c5f037b59a4a0d675dd6'
export TCC_XY_WORKERS=64 TCC_XY_IMAGE_BYTES=4e9 TCC_XY_SECTORS='0,1;0,2;0,0'
echo "MAINCHAIN_FULLQ_START $(date -Is) source=3889 parity=3675"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=1 "$P/check_source_tree.jl"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$P/xy_full_sources_sectors.jl" --self-test
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 \
 "$P/xy_full_sources_sectors.jl" "$R/coverage_run.toml" "$OUT" "$PARITY" 3 \
 > "$P/fullq-$SLURM_JOB_ID.log" 2>&1
grep -E 'FULLQ_(EDGE|DONE)|Elapsed|Maximum resident' "$P/fullq-$SLURM_JOB_ID.log"
echo "JOB_ALL_PASS $(date -Is)"
