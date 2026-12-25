#!/bin/bash
#SBATCH --job-name=dqcp_cpp_bench
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/work/researcher/DQCP_PQMC_20261202_cpp/results/large_n_cpp/logs/slurm_%j_%x.out
#SBATCH --error=/nfs/work/researcher/DQCP_PQMC_20261202_cpp/results/large_n_cpp/logs/slurm_%j_%x.err

set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export MPLBACKEND=Agg

WORKDIR=/nfs/work/researcher/DQCP_PQMC_20261202_cpp
PYTHON=/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python

mkdir -p "${WORKDIR}/results/large_n_cpp/logs"
cd "${WORKDIR}"

echo "=== EPYC 9755 C++ PARITY, ZERO-ALLOC AUDIT & SPEEDUP BENCHMARK ==="
echo "JOB_ID=${SLURM_JOB_ID:-none} NODE=$(hostname) START_TIME=$(date -Is)"
lscpu | grep -E "Model name|Architecture|CPU\(s\)|Flags" | head -n 6 || true

echo "--- 1. Zero-allocation parity audit (test_cpp_parity, DQCP_AUDIT_NEW=1) ---"
(cd cpp_cpu && DQCP_AUDIT_NEW=1 "${PYTHON}" -B -m unittest -v test_cpp_parity)

echo "--- 2. Production-depth benchmark (N=5,8,12; L=130,164,200; repeat=3) ---"
(cd cpp_cpu && "${PYTHON}" -u benchmark_cpp_vs_py.py --suite depth --repeat 3 --output epyc9755_bench_depth.json)

echo "--- 3. Short matrix benchmark (N=5,8,12,16,24,32,48; repeat=2) ---"
(cd cpp_cpu && "${PYTHON}" -u benchmark_cpp_vs_py.py --suite short --repeat 2 --output epyc9755_bench_short.json)

cp -f cpp_cpu/epyc9755_bench_depth.json results/large_n_cpp/epyc9755_bench_depth.json
cp -f cpp_cpu/epyc9755_bench_short.json results/large_n_cpp/epyc9755_bench_short.json

echo "END_TIME=$(date -Is)"
