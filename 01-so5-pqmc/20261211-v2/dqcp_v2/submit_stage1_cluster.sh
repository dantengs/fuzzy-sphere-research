#!/usr/bin/env bash
set -euo pipefail

WORKDIR="${DQCP_V2_WORKDIR:-/nfs/work/researcher/DQCP_PQMC_20261211_so5_v2}"
OUT_DIR="${DQCP_V2_OUT_DIR:-${WORKDIR}/campaigns/stage1_ed_closure_20261211}"
PY="${DQCP_V2_PYTHON:-/nfs/work/researcher/venv_dqcp_v2/bin/python}"
DRY_RUN="${DRY_RUN:-0}"

mkdir -p "${OUT_DIR}/logs" "${OUT_DIR}/points" "${OUT_DIR}/reports"
cd "${WORKDIR}"

RECEIPT="${OUT_DIR}/submission_receipt.json"
if [[ -f "${RECEIPT}" && "${DRY_RUN}" == "0" ]]; then
  echo "ERROR: ${RECEIPT} already exists; refusing duplicate submission." >&2
  exit 1
fi

submit_point() {
  local pid="$1"
  local constraint="$2"
  local cpus="$3"
  local mem="$4"
  local workers="$5"
  local jname="so5v2_${pid}"
  if [[ "${DRY_RUN}" == "1" ]]; then
    echo "[DRY_RUN] sbatch --constraint=${constraint} --cpus-per-task=${cpus} --mem=${mem} --job-name=${jname} POINT_ID=${pid} WORKERS=${workers}" >&2
    echo "DRY_${pid}"
  else
    sbatch --parsable \
      --partition=normal \
      --constraint="${constraint}" \
      --nodes=1 \
      --ntasks=1 \
      --cpus-per-task="${cpus}" \
      --threads-per-core=1 \
      --hint=nomultithread \
      --mem="${mem}" \
      --time=16:00:00 \
      --job-name="${jname}" \
      --output="${OUT_DIR}/logs/${pid}_%j.out" \
      --error="${OUT_DIR}/logs/${pid}_%j.err" \
      --export="ALL,DQCP_V2_WORKDIR=${WORKDIR},DQCP_V2_OUT_DIR=${OUT_DIR},DQCP_V2_PYTHON=${PY},DQCP_V2_POINT_ID=${pid},DQCP_V2_WORKERS=${workers}" \
      dqcp_v2/cluster_stage1_point.sbatch
  fi
}

# Map 4 Stage-1 points onto 4 immediately idle dedicated compute nodes:
# - N8_g1.0   -> epyc7j13 (128 physical cores, 256 hardware threads; request 128 physical cores)
# - N12_g0.8  -> epyc9755 #1 (256 physical cores)
# - N12_g1.0  -> epyc9755 #2 (256 physical cores)
# - N12_g1.2  -> epyc9755 #3 (256 physical cores)
J_N8=$(submit_point  "N8_g1.0"  "epyc7j13" "128" "180G" "128")
J_12A=$(submit_point "N12_g0.8" "epyc9755" "256" "260G" "256")
J_12B=$(submit_point "N12_g1.0" "epyc9755" "256" "260G" "256")
J_12C=$(submit_point "N12_g1.2" "epyc9755" "256" "260G" "256")

if [[ "${DRY_RUN}" == "1" ]]; then
  echo "[DRY_RUN] aggregator afterany:${J_N8}:${J_12A}:${J_12B}:${J_12C}"
  exit 0
fi

J_AGG=$(sbatch --parsable \
  --partition=normal \
  --dependency="afterany:${J_N8}:${J_12A}:${J_12B}:${J_12C}" \
  --job-name="so5v2_s1_agg" \
  --nodes=1 \
  --ntasks=1 \
  --cpus-per-task=8 \
  --mem=32G \
  --time=01:00:00 \
  --output="${OUT_DIR}/logs/aggregate_%j.out" \
  --error="${OUT_DIR}/logs/aggregate_%j.err" \
  --wrap="export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONPATH=${WORKDIR}; cd ${WORKDIR} && ${PY} -u -B -m dqcp_v2.cluster_stage1_campaign --mode aggregate --out-dir ${OUT_DIR}")

cat > "${RECEIPT}" <<EOF
{
  "campaign": "stage1_ed_closure_20261211",
  "submitted_at": "$(date -Is)",
  "workdir": "${WORKDIR}",
  "out_dir": "${OUT_DIR}",
  "python": "${PY}",
  "point_jobs": {
    "N8_g1.0": ${J_N8},
    "N12_g0.8": ${J_12A},
    "N12_g1.0": ${J_12B},
    "N12_g1.2": ${J_12C}
  },
  "aggregate_job": ${J_AGG}
}
EOF

echo "SUBMITTED STAGE-1 JOBS: N8_g1.0=${J_N8}, N12_g0.8=${J_12A}, N12_g1.0=${J_12B}, N12_g1.2=${J_12C}, AGG=${J_AGG}"
sleep 2
squeue -u "${USER}" -o "%10i %10P %18j %10T %8M %6D %R"
