#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --job-name=ZhouSO5V003Smoke
#SBATCH --output=/nfs/work/researcher/ZhouSO5ResumeV003_20260923/results/smoke-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouSO5ResumeV003_20260923/results/smoke-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouSO5ResumeV003_20260923
PACKAGE=/nfs/work/researcher/ZhouN10Matvec256_20260923/FuzzifiED.jl
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
test "$(sha256sum "$PACKAGE/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
mkdir -p "$ROOT/results" "$ROOT/depot"

run_case() {
  "$JULIA" --startup-file=no --project="$PACKAGE" --threads=4 \
    "$ROOT/scripts/run_so5_resume.jl" "$@"
}

echo "PHASE=N4_CACHED_FIRST_BLOCK"
ZHOU_STOP_AFTER_BLOCKS=1 run_case 4 0.9437 4 "$ROOT/results/n4_cached" 2
echo "PHASE=N4_CACHED_RESUME"
run_case 4 0.9437 4 "$ROOT/results/n4_cached" 2
test "$(find "$ROOT/results/n4_cached/blocks" -type d -name result.ckpt | wc -l)" -eq 18
grep -q 'status=ORIGINAL_FILTER_MATCH_FOUND' "$ROOT/results/n4_cached/coverage.txt"
grep -q 'segment_cache_hits=' "$ROOT/results/n4_cached/coverage.txt"
echo "PHASE=N4_CACHED_NO_NEW_SOLVES"
run_case 4 0.9437 4 "$ROOT/results/n4_cached" 2

echo "PHASE=N4_UNCACHED_CONTROL"
SO5_SEG_CACHE_MIB=0 run_case 4 0.9437 4 "$ROOT/results/n4_uncached" 2
grep -q 'status=ORIGINAL_FILTER_MATCH_FOUND' "$ROOT/results/n4_uncached/coverage.txt"
python3 "$ROOT/scripts/verify_so5_v003_smoke.py" \
  "$ROOT/results/n4_cached/raw_spectrum.tsv" \
  "$ROOT/results/n4_uncached/raw_spectrum.tsv"

echo "PHASE=N6_C2_SPOT"
ZHOU_BLOCKS=s0_s0_L2 run_case 6 0.9437 8 "$ROOT/results/n6_l2" 2
python3 "$ROOT/scripts/verify_so5_v003_smoke.py" \
  "$ROOT/results/n6_l2/raw_spectrum.tsv"
echo "PASS=SO5_V003_C2_CACHE_RESUME_SMOKE"
