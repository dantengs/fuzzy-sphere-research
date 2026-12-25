#!/bin/bash
set -euo pipefail

WORKDIR="${PQMC_WORKDIR:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal}"
PY="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
BASE_OUT="${PQMC_BASE_OUT:-${WORKDIR}/campaigns/fss_production}"
PHASE_A_OUT="${PQMC_PHASE_A_OUT:-${WORKDIR}/campaigns/fss_phase_a_g1.15}"
OUT="${PQMC_PHASE_A2_OUT:-${WORKDIR}/campaigns/fss_phase_a2_g1.15}"
DRY_RUN="${DRY_RUN:-0}"

cd "${WORKDIR}"
test -f "${WORKDIR}/cpp_cpu/libdqcp_cpu.so"
test -f "${PHASE_A_OUT}/ctrl1_N32_g1.15_dt0.02.json"
test -f "${PHASE_A_OUT}/ctrl2_N32_g1.15_theta2x.json"
test -f "${PHASE_A_OUT}/ctrl4_N32_g1.15_long_therm_cum3200.json"
mkdir -p "${OUT}/logs" "${OUT}/reports_interim" "${OUT}/reports"

"${PY}" cluster/run_cpp_fss_phase_a2.py --phase-a-dir "${PHASE_A_OUT}" --write-plan "${OUT}/phase_a2_plan.json"
TASK_ROWS=$("${PY}" cluster/run_cpp_fss_phase_a2.py --phase-a-dir "${PHASE_A_OUT}" --list-tasks)

echo "=== PHASE A2 LONG-THERMALIZATION SUBMISSION (g = 1.15, epyc9755) ==="
echo "WORKDIR=${WORKDIR}"
echo "OUT=${OUT}"

ALL_IDS=()
FAST_IDS=()
PAIRS=()
RECEIPT_SH=$(mktemp "${OUT}/submission_commands.XXXXXX")
trap 'rm -f "${RECEIPT_SH}"' EXIT
printf '#!/bin/bash\nset -euo pipefail\n# Generated at %s\n' "$(date -Is)" > "${RECEIPT_SH}"

while IFS=$'\t' read -r tid cpus mem tlim est_h grp; do
    [[ -z "${tid}" ]] && continue
    WRAP="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
if [[ -d \"${WORKDIR}/cpp_cpu/runtime_libs\" ]]; then
    export LD_LIBRARY_PATH=\"${WORKDIR}/cpp_cpu/runtime_libs:\${LD_LIBRARY_PATH:-}\"
fi
cd \"${WORKDIR}\"
{
    echo '=== SLURM PHASE A2 JOB ==='
    echo \"JOB_ID=\${SLURM_JOB_ID:-none} NAME=\${SLURM_JOB_NAME:-none} NODE=\$(hostname) CPUS=\${SLURM_CPUS_PER_TASK:-unset}\"
    echo \"START_TIME=\$(date -Is) TASK=${tid}\"
} >&2
\"${PY}\" -u cluster/run_cpp_fss_phase_a2.py --phase-a-dir \"${PHASE_A_OUT}\" --out-dir \"${OUT}\" --only-task \"${tid}\"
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
        --job-name="${tid}"
        --output="${OUT}/logs/%j_%x.out"
        --error="${OUT}/logs/%j_%x.err"
        --wrap="${WRAP}"
    )
    if [[ "${DRY_RUN}" == "1" ]]; then
        jid="DRY_${#ALL_IDS[@]}"
    else
        raw_jid=$("${CMD[@]}")
        jid="${raw_jid%%;*}"
        if [[ ! "${jid}" =~ ^[0-9]+$ ]]; then
            echo "ERROR: unexpected sbatch output for ${tid}: '${raw_jid}'" >&2
            exit 1
        fi
    fi
    ALL_IDS+=("${jid}")
    if [[ "${grp}" == "fast" ]]; then
        FAST_IDS+=("${jid}")
    fi
    PAIRS+=("${jid}|${tid}|${cpus}|${mem}|${tlim}|${est_h}|${grp}")
    printf '# job=%s task=%s group=%s cpus=%s mem=%s time=%s est_h=%s\n' "${jid}" "${tid}" "${grp}" "${cpus}" "${mem}" "${tlim}" "${est_h}" >> "${RECEIPT_SH}"
    printf '%q ' "${CMD[@]}" >> "${RECEIPT_SH}"
    printf '\n' >> "${RECEIPT_SH}"
    printf '%s [%s epyc9755/%sc/%s/%s est=%sh] %s\n' "${jid}" "${grp}" "${cpus}" "${mem}" "${tlim}" "${est_h}" "${tid}"
done <<< "${TASK_ROWS}"

[[ "${#ALL_IDS[@]}" -eq 6 ]] || { echo "ERROR expected 6 jobs, got ${#ALL_IDS[@]}" >&2; exit 1; }
FAST_DEP=$(IFS=:; echo "${FAST_IDS[*]}")
ALL_DEP=$(IFS=:; echo "${ALL_IDS[*]}")

submit_an() {
    local name="$1" dep="$2" rdir="$3"
    local wrap="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
cd \"${WORKDIR}\"
\"${PY}\" -u cluster/analyze_fss_phase_a2.py --base-dir \"${BASE_OUT}\" --phase-a-dir \"${PHASE_A_OUT}\" --phase-a2-dir \"${OUT}\" --out-dir \"${rdir}\""
    local cmd=(
        sbatch --parsable
        --partition=normal --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=32G --time=01:00:00
        --dependency="afterany:${dep}"
        --job-name="${name}"
        --output="${OUT}/logs/%j_${name}.out"
        --error="${OUT}/logs/%j_${name}.err"
        --wrap="${wrap}"
    )
    if [[ "${DRY_RUN}" == "1" ]]; then
        echo "DRY_${name}"
    else
        local raw
        raw=$("${cmd[@]}")
        local jid="${raw%%;*}"
        [[ "${jid}" =~ ^[0-9]+$ ]] || { echo "ERROR bad jid for ${name}: ${raw}" >&2; exit 1; }
        printf '# analyze=%s job=%s dep=afterany:%s\n' "${name}" "${jid}" "${dep}" >> "${RECEIPT_SH}"
        printf '%q ' "${cmd[@]}" >> "${RECEIPT_SH}"
        printf '\n' >> "${RECEIPT_SH}"
        echo "${jid}"
    fi
}

INT_JID=$(submit_an "dqcp_a2_interim" "${FAST_DEP}" "${OUT}/reports_interim")
FIN_JID=$(submit_an "dqcp_a2_final" "${ALL_DEP}" "${OUT}/reports")
printf '%s [afterany:%s] dqcp_a2_interim\n' "${INT_JID}" "${FAST_DEP}"
printf '%s [afterany:%s] dqcp_a2_final\n' "${FIN_JID}" "${ALL_DEP}"

chmod +x "${RECEIPT_SH}"
mv -f "${RECEIPT_SH}" "${OUT}/submission_commands.sh"
trap - EXIT

"${PY}" - "${OUT}/submission_receipt.json" "${WORKDIR}" "${BASE_OUT}" "${PHASE_A_OUT}" "${OUT}" \
    "${INT_JID}" "${FAST_DEP}" "${FIN_JID}" "${ALL_DEP}" "${DRY_RUN}" "${PAIRS[@]}" <<'PY'
import datetime, json, sys
from pathlib import Path

rpath, wd, base_out, pa_out, out, int_jid, fdep, fin_jid, adep, dry, *pairs = sys.argv[1:]
jobs = []
for item in pairs:
    jid, tid, cpus, mem, tlim, est_h, grp = item.split("|", 6)
    jobs.append({
        "job_id": jid,
        "task_id": tid,
        "group": grp,
        "constraint": "epyc9755",
        "cpus": int(cpus),
        "mem": mem,
        "time_limit": tlim,
        "est_wall_hours": float(est_h),
    })
payload = {
    "schema": 1,
    "campaign": "phase_a2_long_therm_g1.15",
    "submitted_at": datetime.datetime.now().astimezone().isoformat(),
    "dry_run": dry == "1",
    "workdir": wd,
    "base_out": base_out,
    "phase_a_out": pa_out,
    "out_dir": out,
    "jobs": jobs,
    "interim_analyze_job": {"job_id": int_jid, "dependency": f"afterany:{fdep}"},
    "final_analyze_job": {"job_id": fin_jid, "dependency": f"afterany:{adep}"},
}
Path(rpath).write_text(json.dumps(payload, indent=2), encoding="utf-8")
print(f"Wrote receipt: {rpath}")
PY
