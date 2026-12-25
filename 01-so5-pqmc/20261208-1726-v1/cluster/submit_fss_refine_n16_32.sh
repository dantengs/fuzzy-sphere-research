#!/bin/bash
set -euo pipefail

SRC_V4="${PQMC_WORKDIR_V4:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal}"
SRC_V3="${PQMC_WORKDIR_V3:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal_v3}"
PY="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
CAMPAIGNS_ROOT="${SRC_V4}/campaigns"
OUT="${PQMC_REFINE_OUT:-${CAMPAIGNS_ROOT}/fss_refine_n16_32}"
DRY_RUN="${DRY_RUN:-0}"

test -f "${SRC_V4}/cpp_cpu/libdqcp_cpu.so"
test -f "${SRC_V3}/cpp_cpu/libdqcp_cpu.so"
test -f "${SRC_V3}/cpp_cpu/libquadmath.so.0"
test -f "${SRC_V4}/cluster/run_cpp_fss_refine_n16_32.py"
test -f "${SRC_V3}/cluster/run_cpp_fss_refine_n16_32.py"
mkdir -p "${OUT}/logs" "${OUT}/reports"

# Validate all 32 continuation source checkpoints before submitting a single job!
"${PY}" "${SRC_V4}/cluster/run_cpp_fss_refine_n16_32.py" --campaigns-root "${CAMPAIGNS_ROOT}" --verify-ckpts
"${PY}" "${SRC_V4}/cluster/run_cpp_fss_refine_n16_32.py" --campaigns-root "${CAMPAIGNS_ROOT}" --write-plan "${OUT}/refine_plan.json"
TASK_ROWS=$("${PY}" "${SRC_V4}/cluster/run_cpp_fss_refine_n16_32.py" --campaigns-root "${CAMPAIGNS_ROOT}" --list-tasks)

echo "=== 55-JOB FOCUSED N<=32 REFINEMENT SUBMISSION (5x11 MATRIX) ==="
echo "OUT=${OUT}"

IDS=()
PAIRS=()
RECEIPT_SH=$(mktemp "${OUT}/submission_commands.XXXXXX")
trap 'rm -f "${RECEIPT_SH}"' EXIT
printf '#!/bin/bash\nset -euo pipefail\n# Generated at %s\n' "$(date -Is)" > "${RECEIPT_SH}"

while IFS=$'\t' read -r tid kind arch constraint cpus mem tlim n g ct slices gth; do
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
    echo '=== SLURM REFINE N<=32 JOB ==='
    echo \"JOB_ID=\${SLURM_JOB_ID:-none} NAME=\${SLURM_JOB_NAME:-none} NODE=\$(hostname) CPUS=\${SLURM_CPUS_PER_TASK:-unset} ARCH=${arch} KIND=${kind}\"
    echo \"START_TIME=\$(date -Is) TASK=${tid} N=${n} g=${g} c_theta=${ct} slices=${slices} g_theta=${gth}\"
} >&2
\"${PY}\" -u cluster/run_cpp_fss_refine_n16_32.py --campaigns-root \"${CAMPAIGNS_ROOT}\" --out-dir \"${OUT}\" --only-task \"${tid}\"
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
    PAIRS+=("${jid};${tid};${kind};${arch};${constraint};${cpus};${mem};${tlim};${n};${g};${ct};${slices};${gth}")
    printf '# job=%s task=%s kind=%s arch=%s cpus=%s\n' "${jid}" "${tid}" "${kind}" "${arch}" "${cpus}" >> "${RECEIPT_SH}"
    printf '%q ' "${CMD[@]}" >> "${RECEIPT_SH}"
    printf '\n' >> "${RECEIPT_SH}"
    printf '%s [%s/%s/%sc c=%s sl=%s gT=%s] %s\n' "${jid}" "${kind}" "${arch}" "${cpus}" "${ct}" "${slices}" "${gth}" "${tid}"
done <<< "${TASK_ROWS}"

[[ "${#IDS[@]}" -eq 55 ]] || { echo "ERROR expected 55 jobs, got ${#IDS[@]}" >&2; exit 1; }
DEP=$(IFS=:; echo "${IDS[*]}")

AN_WRAP="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
cd \"${SRC_V4}\"
\"${PY}\" -u cluster/analyze_fss_refine_n16_32.py --refine-dir \"${OUT}\" --out-dir \"${OUT}/reports\" --bootstrap 200"

AN_CMD=(
    sbatch --parsable
    --partition=normal --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=48G --time=03:00:00
    --dependency="afterany:${DEP}"
    --job-name="dqcp_refine_n32_analyze"
    --output="${OUT}/logs/%j_refine_analyze.out"
    --error="${OUT}/logs/%j_refine_analyze.err"
    --wrap="${AN_WRAP}"
)
if [[ "${DRY_RUN}" == "1" ]]; then
    AN_JID="DRY_AN"
else
    raw_an=$("${AN_CMD[@]}")
    AN_JID="${raw_an%%;*}"
    [[ "${AN_JID}" =~ ^[0-9]+$ ]] || { echo "ERROR bad analyze jid: ${raw_an}" >&2; exit 1; }
fi
printf '%s [afterany:55jobs] dqcp_refine_n32_analyze\n' "${AN_JID}"
printf '# analyze_job=%s dep=afterany:%s\n' "${AN_JID}" "${DEP}" >> "${RECEIPT_SH}"
printf '%q ' "${AN_CMD[@]}" >> "${RECEIPT_SH}"
printf '\n' >> "${RECEIPT_SH}"

chmod +x "${RECEIPT_SH}"
mv -f "${RECEIPT_SH}" "${OUT}/submission_commands.sh"
trap - EXIT

"${PY}" - "${OUT}/submission_receipt.json" "${SRC_V4}" "${SRC_V3}" "${OUT}" "${AN_JID}" "${DEP}" "${DRY_RUN}" "${PAIRS[@]}" <<'PY'
import datetime, json, sys
from pathlib import Path

rpath, v4, v3, out, an_jid, dep, dry, *pairs = sys.argv[1:]
jobs = []
for item in pairs:
    jid, tid, kind, arch, constraint, cpus, mem, tlim, n, g, ct, sl, gth = item.split(";", 12)
    jobs.append({
        "job_id": jid, "task_id": tid, "kind": kind, "arch": arch,
        "constraint": constraint, "cpus": int(cpus), "mem": mem, "time_limit": tlim,
        "n": int(n), "g": float(g), "c_theta": float(ct), "slices": int(sl), "g_theta": float(gth),
    })
payload = {
    "schema": 1,
    "campaign": "refine_n16_32_5x11",
    "submitted_at": datetime.datetime.now().astimezone().isoformat(),
    "dry_run": dry == "1",
    "workdir_v4": v4,
    "workdir_v3": v3,
    "out_dir": out,
    "job_count": len(jobs),
    "jobs": jobs,
    "analyze_job": {"job_id": an_jid, "dependency": f"afterany:{dep}"},
}
Path(rpath).write_text(json.dumps(payload, indent=2), encoding="utf-8")
print(f"Wrote receipt: {rpath}")
PY
