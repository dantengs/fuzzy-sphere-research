#!/bin/bash
# R1 gate v2 (2026-10-28): tolerance + gauge-invariant comparison on the outputs of job 5815, no new solve.
# Control: the frozen script against its own rerun (ref2, job 5817) must pass the same gate.
# Prints LEAN_REGRESS_N8_ALL_PASS (the marker N12_half_lowL_windows.sbatch requires) only if both pass.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --no-requeue
#SBATCH --time=1:00:00
#SBATCH --job-name=XYlean_R1_compare
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Lean_20261028/logs/regress_N8-cmp-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
X=/nfs/work/researcher/Tcc_XY_Missing_20261017
R=/nfs/work/researcher/Tcc_XY_Lean_20261028
source "$B/env.sh"
(cd "$R" && sha256sum -c lean.sha256)
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=8
OUT="$R/regress/N8"
J=("$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=8)
python3 "$X/code/verify_stageB.py" "$OUT/ref"
python3 "$X/code/verify_stageB.py" "$OUT/lean"
echo "$(date +%m-%d_%H:%M:%S) == control: frozen ref vs frozen ref2"
"${J[@]}" "$R/code/lean_compare.jl" "$OUT/ref" "$OUT/ref2" 3 "$OUT/compare_N8_ref_ref2_v2.toml"
echo "$(date +%m-%d_%H:%M:%S) == R1: frozen ref vs lean"
"${J[@]}" "$R/code/lean_compare.jl" "$OUT/ref" "$OUT/lean" 3 "$OUT/compare_N8_v2.toml"
(cd "$R" && sha256sum -c lean.sha256)
echo LEAN_REGRESS_N8_ALL_PASS
