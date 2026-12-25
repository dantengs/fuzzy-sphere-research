#!/bin/bash
#SBATCH --job-name=dqcp_hr_merge
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
WORKDIR="${PQMC_WORKDIR:-${SLURM_SUBMIT_DIR:?}}"
PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
cd "${WORKDIR}"

OUT_ED="${WORKDIR}/results/high_rank_cpp/ed_verify"
OUT_LARGE="${WORKDIR}/results/high_rank_cpp/large_sphere"
ED_REF="${WORKDIR}/results/tcc_reference/tcc_higher_order_N5_12.json"

echo "=== MERGE, RICHARDSON & SUMMARY (HIGH-RANK C++ EXTENDED) ==="
echo "job=${SLURM_JOB_ID:-none} host=$(hostname) start=$(date -Is)"

# 1. Reconcile Richardson & extract ED-compared summary for ed_verify (N=5, 8)
"${PYTHON}" -u cluster/run_cpp_high_rank_spectrum.py \
    --suite ed_verify --preset extended \
    --workers 192 --chains 576 --warmup 250 --sweeps 800 --batch-sweeps 200 --measure-every 1 \
    --out-dir "${OUT_ED}" --reconcile-richardson --extract-summary --ed-reference "${ED_REF}"

# 2. Merge all 2-shard tasks in large_sphere (N=12_dt02, N16, N20, N24, N32)
for tid in N12_dt02 N16_dt04 N20_dt04 N24_dt04 N32_dt04; do
    "${PYTHON}" -u cluster/run_cpp_high_rank_spectrum.py \
        --suite large_sphere --preset extended --only-task "${tid}" \
        --workers 192 --chains 384 --warmup 250 --sweeps 800 --batch-sweeps 200 --measure-every 2 \
        --shard-count 2 --merge-shards --out-dir "${OUT_LARGE}"
done

# 3. Reconcile N12 Richardson & extract full N=12..32 summary
"${PYTHON}" -u cluster/run_cpp_high_rank_spectrum.py \
    --suite large_sphere --preset extended \
    --workers 192 --chains 384 --warmup 250 --sweeps 800 --batch-sweeps 200 --measure-every 2 \
    --out-dir "${OUT_LARGE}" --reconcile-richardson --extract-summary --ed-reference "${ED_REF}"

echo "end=$(date -Is)"
