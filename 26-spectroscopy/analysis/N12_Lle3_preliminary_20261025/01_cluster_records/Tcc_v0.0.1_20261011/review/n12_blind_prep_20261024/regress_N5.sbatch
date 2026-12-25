#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread --mem=100G
#SBATCH --constraint=epyc9755 --exclude=example-node-384-[0,2,4]
#SBATCH --time=04:00:00
#SBATCH --job-name=n12prep_regress_N5
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/n12_blind_prep_20261024/regress_N5-%j.out
# N5 regression of the two patched scripts against the unmodified originals / accepted exports.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; X=/nfs/work/researcher/Tcc_XY_Missing_20261017
P=$B/review/n12_blind_prep_20261024; O=$B/results/n12prep_regress_N5_20261024
test -e $O && { echo "REGRESS_FAIL output exists: $O"; exit 1; }; mkdir -p $O
source $B/env.sh
export OPENBLAS_NUM_THREADS=1
CFG=$X/inputs/N5/coverage_run.toml
J="$JULIA --startup-file=no --project=$TCC_PROJECT --threads=64"
FAIL=0
echo "REGRESS_START $(date -Is) $(hostname)"
sha256sum $P/parity_run_targetonly.jl $P/xy_full_sources_sectors.jl $P/compare_fullq.py

# (1) parity: original code_v024 script vs patched script with PARITY_TARGET_ONLY unset -> byte-identical outputs
export TCC_GIT_COMMIT="$(cat $B/code_v024/COMMIT)"
$J $B/code_v024/v024/Tcc_v0.0.1/bench/parity_run.jl $CFG $O/parity_orig targets > $O/parity_orig.log 2>&1 || { echo FAIL parity_orig; FAIL=1; }
$J $P/parity_run_targetonly.jl $CFG $O/parity_patched targets > $O/parity_patched.log 2>&1 || { echo FAIL parity_patched; FAIL=1; }
for f in parity.csv parity_kk.csv parity_summary.toml; do
  cmp -s $O/parity_orig/$f $O/parity_patched/$f && echo "PARITY_SAME $f" || { echo "PARITY_DIFF $f"; FAIL=1; }
done

# (2) fullQ: patched script, all six pairs (default) and N12-style subset, vs accepted N5 export
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" TCC_XY_TCC_SOURCE=$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl TCC_XY_WORKERS=64
REF=$X/fullQ/N5/xy_blocks_raw.csv
grep -E '^script_sha256' $X/fullQ/N5/run_manifest.toml; sha256sum $X/code/xy_full_sources.jl
$J $P/xy_full_sources_sectors.jl $CFG $O/fullq_all $X/inputs/N5/parity_kk.csv 4 > $O/fullq_all.log 2>&1 || { echo FAIL fullq_all; FAIL=1; }
python3 $P/compare_fullq.py $O/fullq_all/N5/xy_blocks_raw.csv $REF s0_s0,s0_s1,s0_s2,s1_s2,s1_s1,s2_s2 || FAIL=1
TCC_XY_SECTORS="0,1;0,2;0,0" $J $P/xy_full_sources_sectors.jl $CFG $O/fullq_sub $X/inputs/N5/parity_kk.csv 4 > $O/fullq_sub.log 2>&1 || { echo FAIL fullq_sub; FAIL=1; }
python3 $P/compare_fullq.py $O/fullq_sub/N5/xy_blocks_raw.csv $REF s0_s0,s0_s1,s0_s2 || FAIL=1

echo "REGRESS_END $(date -Is)"
[ $FAIL -eq 0 ] && echo REGRESS_ALL_PASS || { echo REGRESS_FAIL; exit 1; }
