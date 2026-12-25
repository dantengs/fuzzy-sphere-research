#!/bin/bash
set -euo pipefail
WORKDIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "${WORKDIR}"
PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
OUT="${PQMC_G_CAL_OUT:-${WORKDIR}/campaigns/g_cal_n5_8_12}"
SHARDS="${PQMC_G_CAL_SHARDS:-1}"
CHAINS="${PQMC_G_CAL_CHAINS:-768}"
# Optional blind comparisons; no reference is consulted by production jobs.
ED_ARGS=()
for reference in "$@"; do ED_ARGS+=(--ed-reference "${reference}"); done
COMMON=(--suite ed_g_cal --preset calibration --chains "${CHAINS}" --warmup 250
    --sweeps 800 --batch-sweeps 200 --measure-every 1 --n-anchors 8
    --shard-count "${SHARDS}" --out-dir "${OUT}")
TASKS=$("${PYTHON}" cluster/run_cpp_g_calibration.py "${COMMON[@]}" --workers 192 \
    --list-tasks --write-plan "${OUT}/campaign_plan.json" "${ED_ARGS[@]}")
mkdir -p "${OUT}/logs"
IDS=()
RECEIPT=$(mktemp "${OUT}/submission_receipt.XXXXXX")
trap 'mv -f "${RECEIPT}" "${OUT}/submission_commands.sh"' EXIT
while IFS= read -r tid; do
    for ((shard=0; shard<SHARDS; shard++)); do
        jid=$(PQMC_WORKDIR="${WORKDIR}" sbatch --parsable \
            --job-name="gcal_${tid}_s${shard}" \
            --output="${OUT}/logs/%j_%x.out" --error="${OUT}/logs/%j_%x.err" \
            cluster/epyc9755_g_cal.sbatch "${COMMON[@]}" --only-task "${tid}" --shard-index "${shard}")
        IDS+=("${jid%%;*}")
        printf '# job=%s\n' "${jid}" >> "${RECEIPT}"
        printf '%q ' sbatch --job-name="gcal_${tid}_s${shard}" \
            --output="${OUT}/logs/%j_%x.out" --error="${OUT}/logs/%j_%x.err" \
            cluster/epyc9755_g_cal.sbatch "${COMMON[@]}" --only-task "${tid}" --shard-index "${shard}" >> "${RECEIPT}"
        printf '\n' >> "${RECEIPT}"
        printf '%s %s shard=%s\n' "${jid}" "${tid}" "${shard}"
    done
done <<< "${TASKS}"
DEP=$(IFS=:; echo "${IDS[*]}")
printf '%q ' sbatch --dependency="afterok:${DEP}" --output="${OUT}/logs/%j_merge.out" \
    --error="${OUT}/logs/%j_merge.err" cluster/merge_g_cal.sbatch "${COMMON[@]}" "${ED_ARGS[@]}" >> "${RECEIPT}"
printf '\n' >> "${RECEIPT}"
MERGE_ID=$(PQMC_WORKDIR="${WORKDIR}" sbatch --parsable --dependency="afterok:${DEP}" \
    --output="${OUT}/logs/%j_merge.out" --error="${OUT}/logs/%j_merge.err" \
    cluster/merge_g_cal.sbatch "${COMMON[@]}" "${ED_ARGS[@]}")
printf '# merge_job=%s\n' "${MERGE_ID}" >> "${RECEIPT}"
printf '%s\n' "${MERGE_ID}"
