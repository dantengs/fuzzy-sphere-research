#!/bin/bash
set -euo pipefail

WORKDIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "${WORKDIR}"

LOG_DIR="${WORKDIR}/results/high_rank_cpp/logs"
OUT_ED="${WORKDIR}/results/high_rank_cpp/ed_verify"
OUT_LARGE="${WORKDIR}/results/high_rank_cpp/large_sphere"
mkdir -p "${LOG_DIR}" "${OUT_ED}" "${OUT_LARGE}/shards"

PROD_IDS=()
submit_hr() {
    local jname="$1"
    shift
    local jid
    jid=$(PQMC_WORKDIR="${WORKDIR}" sbatch --parsable \
        --job-name="${jname}" \
        --output="${LOG_DIR}/slurm_%j_${jname}.out" \
        --error="${LOG_DIR}/slurm_%j_${jname}.err" \
        cluster/epyc9755_high_rank_cpp.sbatch "$@")
    PROD_IDS+=("${jid}")
    echo "${jid} ${jname} $*"
}

LARGE_COMMON=(--suite large_sphere --preset extended --chains 384 --warmup 250 --sweeps 800 --batch-sweeps 200 --measure-every 2 --out-dir "${OUT_LARGE}")
ED_COMMON=(--suite ed_verify --preset extended --chains 576 --warmup 250 --sweeps 800 --batch-sweeps 200 --measure-every 1 --out-dir "${OUT_ED}")

# Wave 1 (LPT — largest spheres first, saturates 4 idle EPYC 9755 nodes immediately)
for s in 0 1; do
    submit_hr "hr_N32_s${s}" "${LARGE_COMMON[@]}" --only-task N32_dt04 --shard-count 2 --shard-index "${s}"
done
for s in 0 1; do
    submit_hr "hr_N24_s${s}" "${LARGE_COMMON[@]}" --only-task N24_dt04 --shard-count 2 --shard-index "${s}"
done

# Wave 2 (flows onto the 4 nodes in LPT order as Wave 1 finishes)
for s in 0 1; do
    submit_hr "hr_N20_s${s}" "${LARGE_COMMON[@]}" --only-task N20_dt04 --shard-count 2 --shard-index "${s}"
done
for s in 0 1; do
    submit_hr "hr_N12_dt02_s${s}" "${LARGE_COMMON[@]}" --only-task N12_dt02 --shard-count 2 --shard-index "${s}"
done
for s in 0 1; do
    submit_hr "hr_N16_s${s}" "${LARGE_COMMON[@]}" --only-task N16_dt04 --shard-count 2 --shard-index "${s}"
done
submit_hr "hr_N12_dt04" "${LARGE_COMMON[@]}" --only-task N12_dt04

# Wave 3 (ED verification dual-dt Richardson at N=8 and N=5, 23 channels extended)
submit_hr "hr_N08_dt02" "${ED_COMMON[@]}" --only-task N08_dt02
submit_hr "hr_N05_dt01" "${ED_COMMON[@]}" --only-task N05_dt01
submit_hr "hr_N08_dt04" "${ED_COMMON[@]}" --only-task N08_dt04
submit_hr "hr_N05_dt02" "${ED_COMMON[@]}" --only-task N05_dt02

# Auto-merge, Richardson reconciliation & ED summary dependent on all production jobs
DEP=$(IFS=:; echo "${PROD_IDS[*]}")
MERGE_ID=$(PQMC_WORKDIR="${WORKDIR}" sbatch --parsable \
    --dependency="afterok:${DEP}" \
    --output="${LOG_DIR}/slurm_%j_merge.out" \
    --error="${LOG_DIR}/slurm_%j_merge.err" \
    cluster/merge_high_rank_cpp.sbatch)
echo "${MERGE_ID} dqcp_hr_merge --dependency=afterok:${DEP}"
