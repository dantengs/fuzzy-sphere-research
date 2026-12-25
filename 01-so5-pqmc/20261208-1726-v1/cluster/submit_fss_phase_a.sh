#!/bin/bash
set -euo pipefail

WORKDIR="${PQMC_WORKDIR:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal}"
PY="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
BASE_OUT="${PQMC_BASE_OUT:-${WORKDIR}/campaigns/fss_production}"
OUT="${PQMC_PHASE_A_OUT:-${WORKDIR}/campaigns/fss_phase_a_g1.15}"
DRY_RUN="${DRY_RUN:-0}"

cd "${WORKDIR}"
test -f "${WORKDIR}/cpp_cpu/libdqcp_cpu.so"
test -f "${BASE_OUT}/N32_g1.15_strang4_dt0.04.json"
test -f "${BASE_OUT}/N48_g1.15_strang4_dt0.04.json"
mkdir -p "${OUT}/logs" "${OUT}/reports"

"${PY}" cluster/run_cpp_fss_phase_a.py --write-plan "${OUT}/phase_a_plan.json"
TASK_ROWS=$("${PY}" cluster/run_cpp_fss_phase_a.py --list-tasks)

echo "=== PHASE A SYSTEMATICS SUBMISSION (g = 1.15, epyc9755) ==="
echo "WORKDIR=${WORKDIR}"
echo "BASE_OUT=${BASE_OUT}"
echo "OUT=${OUT}"

IDS=()
PAIRS=()
RECEIPT_SH=$(mktemp "${OUT}/submission_commands.XXXXXX")
trap 'rm -f "${RECEIPT_SH}"' EXIT
printf '#!/bin/bash\nset -euo pipefail\n# Generated at %s\n' "$(date -Is)" > "${RECEIPT_SH}"

while IFS=$'\t' read -r tid cpus mem tlim est_h; do
    [[ -z "${tid}" ]] && continue
    WRAP="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
if [[ -d \"${WORKDIR}/cpp_cpu/runtime_libs\" ]]; then
    export LD_LIBRARY_PATH=\"${WORKDIR}/cpp_cpu/runtime_libs:\${LD_LIBRARY_PATH:-}\"
fi
cd \"${WORKDIR}\"
{
    echo '=== SLURM PHASE A CONTROL JOB ==='
    echo \"JOB_ID=\${SLURM_JOB_ID:-none} NAME=\${SLURM_JOB_NAME:-none} NODE=\$(hostname) CPUS=\${SLURM_CPUS_PER_TASK:-unset}\"
    echo \"START_TIME=\$(date -Is) TASK=${tid}\"
} >&2
\"${PY}\" -u cluster/run_cpp_fss_phase_a.py --out-dir \"${OUT}\" --only-task \"${tid}\"
echo \"END_TIME=\$(date -Is)\" >&2"

    CMD=(
        sbatch --parsable
        --partition=normal
        --constraint=epyc9755
        --nodes=1
        --ntasks=1
        --cpus-per-task="${cpus}"
        --threads-per-core=1
        --hint=nomultithread
        --mem="${mem}"
        --time="${tlim}"
        --job-name="pa_${tid}"
        --output="${OUT}/logs/%j_%x.out"
        --error="${OUT}/logs/%j_%x.err"
        --wrap="${WRAP}"
    )
    if [[ "${DRY_RUN}" == "1" ]]; then
        jid="DRY_${#IDS[@]}"
    else
        raw_jid=$("${CMD[@]}")
        jid="${raw_jid%%;*}"
        if [[ ! "${jid}" =~ ^[0-9]+$ ]]; then
            echo "ERROR: unexpected sbatch output for ${tid}: '${raw_jid}'" >&2
            exit 1
        fi
    fi
    IDS+=("${jid}")
    PAIRS+=("${jid}|${tid}|${cpus}|${mem}|${tlim}|${est_h}")
    printf '# job=%s task=%s cpus=%s mem=%s time=%s est_h=%s\n' "${jid}" "${tid}" "${cpus}" "${mem}" "${tlim}" "${est_h}" >> "${RECEIPT_SH}"
    printf '%q ' "${CMD[@]}" >> "${RECEIPT_SH}"
    printf '\n' >> "${RECEIPT_SH}"
    printf '%s [epyc9755/%sc/%s/%s est=%sh] %s\n' "${jid}" "${cpus}" "${mem}" "${tlim}" "${est_h}" "${tid}"
done <<< "${TASK_ROWS}"

[[ "${#IDS[@]}" -eq 5 ]] || { echo "ERROR expected 5 jobs, got ${#IDS[@]}" >&2; exit 1; }
DEP=$(IFS=:; echo "${IDS[*]}")

AN_WRAP="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
cd \"${WORKDIR}\"
\"${PY}\" -u cluster/analyze_fss_phase_a.py --base-dir \"${BASE_OUT}\" --phase-a-dir \"${OUT}\" --out-dir \"${OUT}/reports\""

AN_CMD=(
    sbatch --parsable
    --partition=normal
    --nodes=1
    --ntasks=1
    --cpus-per-task=4
    --mem=32G
    --time=01:00:00
    --dependency="afterany:${DEP}"
    --job-name="dqcp_phase_a_analyze"
    --output="${OUT}/logs/%j_phase_a_analyze.out"
    --error="${OUT}/logs/%j_phase_a_analyze.err"
    --wrap="${AN_WRAP}"
)
if [[ "${DRY_RUN}" == "1" ]]; then
    AN_JID="DRY_AN"
else
    raw_an=$("${AN_CMD[@]}")
    AN_JID="${raw_an%%;*}"
    if [[ ! "${AN_JID}" =~ ^[0-9]+$ ]]; then
        echo "ERROR: unexpected analyze sbatch output: '${raw_an}'" >&2
        exit 1
    fi
fi
printf '%s [afterany:%s] dqcp_phase_a_analyze\n' "${AN_JID}" "${DEP}"
printf '# analyze_job=%s dep=afterany:%s\n' "${AN_JID}" "${DEP}" >> "${RECEIPT_SH}"
printf '%q ' "${AN_CMD[@]}" >> "${RECEIPT_SH}"
printf '\n' >> "${RECEIPT_SH}"

chmod +x "${RECEIPT_SH}"
mv -f "${RECEIPT_SH}" "${OUT}/submission_commands.sh"
trap - EXIT

"${PY}" - "${OUT}/submission_receipt.json" "${WORKDIR}" "${BASE_OUT}" "${OUT}" "${AN_JID}" "${DEP}" "${DRY_RUN}" "${PAIRS[@]}" <<'PY'
import datetime, json, sys
from pathlib import Path

rpath, workdir, base_out, out, an_jid, dep, dry, *pairs = sys.argv[1:]
jobs = []
for item in pairs:
    jid, tid, cpus, mem, tlim, est_h = item.split("|", 5)
    jobs.append({
        "job_id": jid,
        "task_id": tid,
        "constraint": "epyc9755",
        "cpus": int(cpus),
        "mem": mem,
        "time_limit": tlim,
        "est_wall_hours": float(est_h),
    })
payload = {
    "schema": 1,
    "campaign": "phase_a_systematics_g1.15",
    "submitted_at": datetime.datetime.now().astimezone().isoformat(),
    "dry_run": dry == "1",
    "workdir": workdir,
    "base_out": base_out,
    "out_dir": out,
    "control_jobs": jobs,
    "analyze_job": {"job_id": an_jid, "dependency": f"afterany:{dep}"},
}
Path(rpath).write_text(json.dumps(payload, indent=2), encoding="utf-8")
print(f"Wrote receipt: {rpath}")
PY
