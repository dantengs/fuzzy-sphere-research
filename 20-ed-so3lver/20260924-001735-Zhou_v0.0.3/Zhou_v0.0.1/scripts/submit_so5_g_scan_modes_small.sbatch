#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --job-name=ZhouGScanModes
#SBATCH --output=/nfs/work/researcher/ZhouGScan_20260923_small/results/scan-modes-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouGScan_20260923_small/results/scan-modes-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouGScan_20260923_small
PKG=/nfs/work/researcher/ZhouSO5DQCP_N10_original_20260923/FuzzifiED.jl
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/ZhouSO5DQCP_N10_original_20260923/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
"$JULIA" --startup-file=no --project="$PKG" --threads=8 \
    "$ROOT/scripts/run_so5_g_scan.jl" "$ROOT/scripts/so5_g_scan_bracket_smoke.toml" \
    "$ROOT/results/scan-bracket-n4-${SLURM_JOB_ID}.toml"
set +e
"$JULIA" --startup-file=no --project="$PKG" --threads=8 \
    "$ROOT/scripts/run_so5_g_scan.jl" "$ROOT/scripts/so5_g_scan_coverage_smoke.toml" \
    "$ROOT/results/scan-coverage-n4-${SLURM_JOB_ID}.toml"
code=$?
set -e
test "$code" -ne 0
python3 - "$ROOT/results/scan-coverage-n4-${SLURM_JOB_ID}.toml" <<'PY'
import sys, tomllib
with open(sys.argv[1], 'rb') as f:
    record = tomllib.load(f)
assert record['status'] == 'failed', record
assert record['failure']['raw_energies'], record
assert record['failure']['raw_c2_expectations'], record
print('Expected missing-target failure preserved raw coverage:', record['failure']['block'])
PY
