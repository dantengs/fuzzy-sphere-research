#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=72:00:00
#SBATCH --job-name=Tcc_v0115_J5_resume
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/j5-v0115-%j.out
set -eo pipefail
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
set -u
R=/nfs/work/researcher/Tcc_v0.0.1_20261011
P=$R/review/j5_v0115_20261012
C=$R/code_v0115/v0115/Tcc_v0.0.1
O=$R/results/j5_v0115_20261012/n11
OLD=$R/results/final2_3333/n11
FROZEN=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40
PY=/cluster/releases/current/software/python/3.13.15/bin/python3
export TCC_GIT_COMMIT=6e2f75ef925f948d89c66496611316958bf7da47
test "$(cat "$R/code_v0115/COMMIT")" = "$TCC_GIT_COMMIT"
test "$($PY "$C/tools/canonical_hash.py" tree "$C")" = b68f728b8a3fe9e59aad2f5691d292e78517b69a9390f2e9df50d952b360ecb7
mkdir -p "$O"
# A Slurm lifetime lock prevents concurrent writers to this output.
exec 9>"$O/.writer.lock"
flock -n 9 || exit 73
if test ! -e "$O/import.complete"; then
  test ! -d "$O/blocks"
  cp -a --reflink=auto "$OLD/blocks" "$O/blocks"
  cp -a "$OLD/manifest.toml" "$O/producer_manifest_v0111.toml"
  cp -a "$OLD/manifest.toml" "$O/manifest.toml"
  cp -a "$OLD/spectrum.tsv" "$O/producer_spectrum_v0111.tsv"
  touch "$O/import.complete"
fi
echo "J5_START job=$SLURM_JOB_ID tag=Tcc_v0.1.15 commit=$TCC_GIT_COMMIT $(date -Is)"
echo "Exclusive 256 physical cores and all node memory; validated action pool=64, BLAS=16"
for N in 4 5 6; do
  "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$C/test/regress.jl" "$N" "$O/tests/regress_N$N" > "$O/tests_regress_N$N.log" 2>&1
  grep -E 'REGRESS|PASS|FAIL' "$O/tests_regress_N$N.log" | tail -4 || true
done
for N in 5 6; do
  "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$C/test/t11_extend.jl" "$N" "$O/tests/extend_N$N" > "$O/tests_extend_N$N.log" 2>&1
  grep -q "EXTEND_PASS N=$N" "$O/tests_extend_N$N.log"
  grep 'EXTEND_PASS' "$O/tests_extend_N$N.log"
done
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$C/bin/tcc.jl" "$P/n11.toml" basis spectrum > "$O/source_extension.log" 2>&1
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$P/source_gate.jl" "$C" "$O" "$OLD" "$FROZEN" > "$O/source_gate.log" 2>&1
grep 'SOURCE_GATE_ALL_PASS' "$O/source_gate.log"
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$C/bin/tcc.jl" "$P/n11.toml" targets > "$O/targets.log" 2>&1
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$P/target_gate.jl" "$C" "$O" > "$O/target_gate.log" 2>&1
grep 'TARGET_GATE_ALL_PASS' "$O/target_gate.log"
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$C/bin/tcc.jl" "$P/n11.toml" kk ope summary > "$O/continuation.log" 2>&1
$PY "$P/compare_results.py" "$O" "$P/reference_3270"
echo "J5_ALL_PASS $(date -Is)"
