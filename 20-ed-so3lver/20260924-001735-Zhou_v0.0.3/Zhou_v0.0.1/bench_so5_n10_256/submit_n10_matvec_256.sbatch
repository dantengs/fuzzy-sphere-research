#!/bin/bash
# Single-block matvec benchmark. Submit only after source hashes are pinned.
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=02:00:00
#SBATCH --job-name=SO5N10Matvec256
#SBATCH --output=so5-n10-matvec-%j.out
#SBATCH --error=so5-n10-matvec-%j.err
set -euo pipefail

: "${SO5_BENCH_DIR:?set remote directory containing benchmark_n10_matvec.jl}"
: "${SO5_PACKAGE_DIR:?set the channel-owned FuzzifiED package directory}"
: "${SO5_DEPOT_PATH:?set the Julia depot path}"
: "${SO5_EXPECT_COMP_SHA:?pin the comp_operator.jl SHA-256}"

export JULIA_DEPOT_PATH="$SO5_DEPOT_PATH"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export SO5_BUILD_WORKERS="${SO5_BUILD_WORKERS:-16}"
export SO5_REPETITIONS="${SO5_REPETITIONS:-3}"

test "$(sha256sum "$SO5_PACKAGE_DIR/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = "$SO5_EXPECT_COMP_SHA"
test -f "$SO5_BENCH_DIR/benchmark_n10_matvec.jl"
test -f "$SO5_BENCH_DIR/launch_256_physical.py"
if [[ -n "${SO5_BASIS_INPUT:-}" ]]; then test -f "$SO5_BASIS_INPUT"; fi

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "PACKAGE=$SO5_PACKAGE_DIR COMP_SOURCE_SHA=$SO5_EXPECT_COMP_SHA"
echo "BLOCK=N10,sA=1,sB=1,L=2 WORKERS=1,8,16,32,64,128,256 REPS=$SO5_REPETITIONS"
cd "$SO5_BENCH_DIR"
command=(python3 "$SO5_BENCH_DIR/launch_256_physical.py" \
  /cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$SO5_PACKAGE_DIR" --threads=256 \
  "$SO5_BENCH_DIR/benchmark_n10_matvec.jl" \
  "$SO5_BENCH_DIR/receipt-${SLURM_JOB_ID}.toml")
if [[ -x /usr/bin/time ]]; then
  /usr/bin/time -v -o "time-${SLURM_JOB_ID}.txt" "${command[@]}"
else
  "${command[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
