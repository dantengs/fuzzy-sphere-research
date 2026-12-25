#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --job-name=beta033-physics-comparison
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922
BASE=/nfs/work/researcher/alpha_0.1.0_memory/alpha020_forecast_fresh_20260921/results/n10
OUT=$1
test -f "$OUT/ANALYSIS_COMPLETE"
export PYTHONPATH="$ROOT/coordinator_tools/vendor"
python3 "$ROOT/coordinator_tools/compare_e2e.py" "$BASE/summary.toml" "$OUT/summary.toml" "$OUT/physics_comparison.json" --baseline-resources "$BASE/telemetry" --candidate-resources "$OUT/telemetry" --cold-build-ledger "$ROOT/conditional_beta033_v1/cold_build_ledger.json"
printf 'PASS_TARGET_PHYSICS_COMPARISON\n' > "$OUT/PHYSICS_COMPARISON_COMPLETE"
