#!/bin/bash
set -euo pipefail

SRC_V4="${PQMC_WORKDIR_V4:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal}"
SRC_V3="${PQMC_WORKDIR_V3:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal_v3}"
PY="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
PHASE_A_OUT="${SRC_V4}/campaigns/fss_phase_a_g1.15"
PHASE_A2_OUT="${SRC_V4}/campaigns/fss_phase_a2_g1.15"
OUT="${PQMC_CORE_OUT:-${SRC_V4}/campaigns/fss_core_therm_n16_32}"
DRY_RUN="${DRY_RUN:-0}"

test -f "${SRC_V4}/cpp_cpu/libdqcp_cpu.so"
test -f "${SRC_V3}/cpp_cpu/libdqcp_cpu.so"
test -f "${SRC_V3}/cpp_cpu/libquadmath.so.0"
test -f "${SRC_V4}/cluster/run_cpp_fss_core_therm.py"
test -f "${SRC_V3}/cluster/run_cpp_fss_core_therm.py"
mkdir -p "${OUT}/logs" "${OUT}/reports"

"${PY}" "${SRC_V4}/cluster/run_cpp_fss_core_therm.py" --write-plan "${OUT}/core_therm_plan.json"
TASK_ROWS=$("${PY}" "${SRC_V4}/cluster/run_cpp_fss_core_therm.py" --list-tasks)

echo "=== 28-POINT CORE-WINDOW LONG-THERMALIZATION SUBMISSION ==="
echo "SRC_V4=${SRC_V4}"
echo "SRC_V3=${SRC_V3}"
echo "OUT=${OUT}"

IDS=()
PAIRS=()
RECEIPT_SH=$(mktemp "${OUT}/submission_commands.XXXXXX")
trap 'rm -f "${RECEIPT_SH}"' EXIT
printf '#!/bin/bash\nset -euo pipefail\n# Generated at %s\n' "$(date -Is)" > "${RECEIPT_SH}"

while IFS=$'\t' read -r tid arch constraint cpus mem tlim n g ct slices gth; do
    [[ -z "${tid}" ]] && continue
    if [[ "${arch}" == "v3" ]]; then
        WD="${SRC_V3}"
    else
        WD="${SRC_V4}"
    fi
    WRAP="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
if [[ -d \"${WD}/cpp_cpu/runtime_libs\" ]]; then
    export LD_LIBRARY_PATH=\"${WD}/cpp_cpu/runtime_libs:\${LD_LIBRARY_PATH:-}\"
fi
cd \"${WD}\"
{
    echo '=== SLURM CORE-THERM JOB ==='
    echo \"JOB_ID=\${SLURM_JOB_ID:-none} NAME=\${SLURM_JOB_NAME:-none} NODE=\$(hostname) CPUS=\${SLURM_CPUS_PER_TASK:-unset} ARCH=${arch}\"
    echo \"START_TIME=\$(date -Is) TASK=${tid} N=${n} g=${g} c_theta=${ct} slices=${slices} g_theta=${gth}\"
} >&2
\"${PY}\" -u cluster/run_cpp_fss_core_therm.py --out-dir \"${OUT}\" --only-task \"${tid}\"
echo \"END_TIME=\$(date -Is)\" >&2"

    CMD=(
        sbatch --parsable
        --partition=normal
        --constraint="${constraint}"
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
    PAIRS+=("${jid};${tid};${arch};${constraint};${cpus};${mem};${tlim};${n};${g};${ct};${slices};${gth}")
    printf '# job=%s task=%s arch=%s constraint=%s cpus=%s\n' "${jid}" "${tid}" "${arch}" "${constraint}" "${cpus}" >> "${RECEIPT_SH}"
    printf '%q ' "${CMD[@]}" >> "${RECEIPT_SH}"
    printf '\n' >> "${RECEIPT_SH}"
    printf '%s [%s/%sc/%s c=%s sl=%s gT=%s] %s\n' "${jid}" "${arch}" "${cpus}" "${constraint}" "${ct}" "${slices}" "${gth}" "${tid}"
done <<< "${TASK_ROWS}"

[[ "${#IDS[@]}" -eq 28 ]] || { echo "ERROR expected 28 jobs, got ${#IDS[@]}" >&2; exit 1; }
DEP=$(IFS=:; echo "${IDS[*]}")

AN_WRAP="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
cd \"${SRC_V4}\"
\"${PY}\" -u cluster/analyze_fss_core_therm.py --core-dir \"${OUT}\" --phase-a-dir \"${PHASE_A_OUT}\" --phase-a2-dir \"${PHASE_A2_OUT}\" --out-dir \"${OUT}/reports\" --bootstrap 200"

AN_CMD=(
    sbatch --parsable
    --partition=normal --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=32G --time=02:00:00
    --dependency="afterany:${DEP}"
    --job-name="dqcp_core_therm_analyze"
    --output="${OUT}/logs/%j_core_therm_analyze.out"
    --error="${OUT}/logs/%j_core_therm_analyze.err"
    --wrap="${AN_WRAP}"
)
if [[ "${DRY_RUN}" == "1" ]]; then
    AN_JID="DRY_AN"
else
    raw_an=$("${AN_CMD[@]}")
    AN_JID="${raw_an%%;*}"
    [[ "${AN_JID}" =~ ^[0-9]+$ ]] || { echo "ERROR bad analyze jid: ${raw_an}" >&2; exit 1; }
fi
printf '%s [afterany:28jobs] dqcp_core_therm_analyze\n' "${AN_JID}"
printf '# analyze_job=%s dep=afterany:%s\n' "${AN_JID}" "${DEP}" >> "${RECEIPT_SH}"
printf '%q ' "${AN_CMD[@]}" >> "${RECEIPT_SH}"
printf '\n' >> "${RECEIPT_SH}"

chmod +x "${RECEIPT_SH}"
mv -f "${RECEIPT_SH}" "${OUT}/submission_commands.sh"
trap - EXIT

"${PY}" - "${OUT}/submission_receipt.json" "${SRC_V4}" "${SRC_V3}" "${OUT}" \
    "${PHASE_A_OUT}" "${PHASE_A2_OUT}" "${AN_JID}" "${DEP}" "${DRY_RUN}" "${PAIRS[@]}" <<'PY'
import datetime, json, sys
from pathlib import Path

rpath, v4, v3, out, pa, pa2, an_jid, dep, dry, *pairs = sys.argv[1:]
jobs = []
for item in pairs:
    jid, tid, arch, constraint, cpus, mem, tlim, n, g, ct, sl, gth = item.split(";", 11)
    jobs.append({
        "job_id": jid, "task_id": tid, "arch": arch, "constraint": constraint,
        "cpus": int(cpus), "mem": mem, "time_limit": tlim,
        "n": int(n), "g": float(g), "c_theta": float(ct), "slices": int(sl), "g_theta": float(gth),
    })
payload = {
    "schema": 1,
    "campaign": "core_therm_n16_32",
    "submitted_at": datetime.datetime.now().astimezone().isoformat(),
    "dry_run": dry == "1",
    "workdir_v4": v4,
    "workdir_v3": v3,
    "out_dir": out,
    "phase_a_out": pa,
    "phase_a2_out": pa2,
    "jobs": jobs,
    "analyze_job": {"job_id": an_jid, "dependency": f"afterany:{dep}"},
}
Path(rpath).write_text(json.dumps(payload, indent=2), encoding="utf-8")
print(f"Wrote receipt: {rpath}")
PY
