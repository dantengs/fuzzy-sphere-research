#!/bin/bash
set -euo pipefail

WORKDIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "${WORKDIR}"

PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
SUITE="${PQMC_FSS_SUITE:-fss_production}"
OUT="${PQMC_FSS_OUT:-${WORKDIR}/campaigns/fss_production}"
WORKERS="${PQMC_FSS_WORKERS:-256}"
CHAINS="${PQMC_FSS_CHAINS:-256}"
WARMUP="${PQMC_FSS_WARMUP:-250}"
SWEEPS="${PQMC_FSS_SWEEPS:-800}"
BATCH_SWEEPS="${PQMC_FSS_BATCH_SWEEPS:-50}"
C_THETA="${PQMC_FSS_C_THETA:-2.4}"
COLLAPSE_N_MIN="${PQMC_FSS_COLLAPSE_N_MIN:-16}"
BOOTSTRAP="${PQMC_FSS_BOOTSTRAP:-200}"
MEM="${PQMC_FSS_MEM:-240G}"
TIME_LIMIT="${PQMC_FSS_TIME:-12:00:00}"
DRY_RUN="${DRY_RUN:-0}"

if [[ ! -f "${WORKDIR}/cpp_cpu/libdqcp_cpu.so" ]]; then
    echo "ERROR: missing ${WORKDIR}/cpp_cpu/libdqcp_cpu.so; build C++ backend on target arch first." >&2
    exit 1
fi

mkdir -p "${OUT}/logs"

COMMON=(
    --suite "${SUITE}"
    --workers "${WORKERS}"
    --chains "${CHAINS}"
    --warmup "${WARMUP}"
    --sweeps "${SWEEPS}"
    --batch-sweeps "${BATCH_SWEEPS}"
    --shard-count 1
    --c-theta "${C_THETA}"
    --out-dir "${OUT}"
)

# Generate deterministic plan and task list first (validates CLI arguments upfront).
RAW_TASKS=$("${PYTHON}" cluster/run_cpp_fss_calibration.py "${COMMON[@]}" \
    --list-tasks --write-plan "${OUT}/campaign_plan.json" --collapse-n-min "${COLLAPSE_N_MIN}")

# Submit heaviest N first (descending N, ascending g within N) to minimize makespan
# across the 5 idle example-node-384-[0-4] nodes. Task IDs and fingerprints are invariant.
TASKS=$(printf '%s\n' "${RAW_TASKS}" | "${PYTHON}" -c '
import re, sys
lines = [line.strip() for line in sys.stdin if line.strip()]
def key(tid):
    m = re.match(r"^N(\d+)_g([^_]+)_", tid)
    return (-int(m.group(1)), float(m.group(2))) if m else (0, 0.0)
for tid in sorted(lines, key=key):
    print(tid)
')

TASK_COUNT=$(printf '%s\n' "${TASKS}" | grep -c . || true)
if [[ "${TASK_COUNT}" -lt 1 ]]; then
    echo "ERROR: empty task list for suite=${SUITE}" >&2
    exit 1
fi

echo "=== FSS PRODUCTION SUBMISSION ==="
echo "WORKDIR=${WORKDIR}"
echo "OUT=${OUT}"
echo "SUITE=${SUITE} TASKS=${TASK_COUNT} WORKERS=${WORKERS} CHAINS=${CHAINS} WARMUP=${WARMUP} SWEEPS=${SWEEPS} C_THETA=${C_THETA} COLLAPSE_N_MIN=${COLLAPSE_N_MIN} BOOTSTRAP=${BOOTSTRAP}"

IDS=()
PAIRS=()
RECEIPT_SH=$(mktemp "${OUT}/submission_commands.XXXXXX")
trap 'rm -f "${RECEIPT_SH}"' EXIT

printf '#!/bin/bash\nset -euo pipefail\n# Generated at %s\n' "$(date -Is)" > "${RECEIPT_SH}"

while IFS= read -r tid; do
    [[ -z "${tid}" ]] && continue
    CMD=(
        sbatch --parsable
        --cpus-per-task="${WORKERS}"
        --mem="${MEM}"
        --time="${TIME_LIMIT}"
        --job-name="fss_${tid}"
        --output="${OUT}/logs/%j_%x.out"
        --error="${OUT}/logs/%j_%x.err"
        cluster/epyc9755_fss_g_cal.sbatch
        "${COMMON[@]}"
        --only-task "${tid}"
    )
    if [[ "${DRY_RUN}" == "1" ]]; then
        jid="DRY_${#IDS[@]}"
    else
        raw_jid=$(PQMC_WORKDIR="${WORKDIR}" PQMC_PYTHON="${PYTHON}" "${CMD[@]}")
        jid="${raw_jid%%;*}"
        if [[ ! "${jid}" =~ ^[0-9]+$ ]]; then
            echo "ERROR: unexpected sbatch output for ${tid}: '${raw_jid}'" >&2
            exit 1
        fi
    fi
    IDS+=("${jid}")
    PAIRS+=("${jid}:${tid}")
    printf '# job=%s task=%s\n' "${jid}" "${tid}" >> "${RECEIPT_SH}"
    printf '%q ' "${CMD[@]}" >> "${RECEIPT_SH}"
    printf '\n' >> "${RECEIPT_SH}"
    printf '%s %s\n' "${jid}" "${tid}"
done <<< "${TASKS}"

if [[ "${#IDS[@]}" -ne "${TASK_COUNT}" ]]; then
    echo "ERROR: submitted ${#IDS[@]} jobs, expected ${TASK_COUNT}" >&2
    exit 1
fi

DEP=$(IFS=:; echo "${IDS[*]}")
ANALYZE_CMD=(
    sbatch --parsable
    --dependency="afterok:${DEP}"
    --job-name="dqcp_fss_analyze"
    --output="${OUT}/logs/%j_analyze.out"
    --error="${OUT}/logs/%j_analyze.err"
    cluster/analyze_fss_g_cal.sbatch
    "${COMMON[@]}"
    --analyze
    --collapse-n-min "${COLLAPSE_N_MIN}"
    --bootstrap "${BOOTSTRAP}"
)

if [[ "${DRY_RUN}" == "1" ]]; then
    ANALYZE_ID="DRY_ANALYZE"
else
    raw_aid=$(PQMC_WORKDIR="${WORKDIR}" PQMC_PYTHON="${PYTHON}" "${ANALYZE_CMD[@]}")
    ANALYZE_ID="${raw_aid%%;*}"
    if [[ ! "${ANALYZE_ID}" =~ ^[0-9]+$ ]]; then
        echo "ERROR: unexpected analysis sbatch output: '${raw_aid}'" >&2
        exit 1
    fi
fi

printf '# analyze_job=%s dependency=afterok:%s\n' "${ANALYZE_ID}" "${DEP}" >> "${RECEIPT_SH}"
printf '%q ' "${ANALYZE_CMD[@]}" >> "${RECEIPT_SH}"
printf '\n' >> "${RECEIPT_SH}"
chmod +x "${RECEIPT_SH}"
mv -f "${RECEIPT_SH}" "${OUT}/submission_commands.sh"
trap - EXIT

"${PYTHON}" - "${OUT}/submission_receipt.json" "${WORKDIR}" "${OUT}" "${SUITE}" \
    "${WORKERS}" "${CHAINS}" "${WARMUP}" "${SWEEPS}" "${BATCH_SWEEPS}" "${C_THETA}" \
    "${COLLAPSE_N_MIN}" "${BOOTSTRAP}" "${MEM}" "${TIME_LIMIT}" "${ANALYZE_ID}" "${DEP}" "${PAIRS[@]}" <<'PY'
import datetime, json, sys
from pathlib import Path

(receipt_path, workdir, out_dir, suite, workers, chains, warmup, sweeps,
 batch_sweeps, c_theta, collapse_n_min, bootstrap, mem, time_limit,
 analyze_id, dep, *pairs) = sys.argv[1:]

jobs = []
for item in pairs:
    jid, tid = item.split(":", 1)
    jobs.append({"job_id": jid, "task_id": tid})

payload = {
    "campaign": suite,
    "submitted_at": datetime.datetime.now().astimezone().isoformat(),
    "cluster": "ResearchCluster",
    "partition": "normal",
    "constraint": "epyc9755",
    "remote_workdir": workdir,
    "remote_out_dir": out_dir,
    "resources_per_task": {
        "nodes": 1,
        "ntasks": 1,
        "cpus_per_task": int(workers),
        "threads_per_core": 1,
        "hint": "nomultithread",
        "mem": mem,
        "time_limit": time_limit,
    },
    "sampling": {
        "workers": int(workers),
        "chains": int(chains),
        "chains_per_core": int(chains) / int(workers),
        "warmup": int(warmup),
        "sweeps": int(sweeps),
        "batch_sweeps": int(batch_sweeps),
        "shard_count": 1,
        "mode": "unsharded",
        "c_theta": float(c_theta),
        "propagator": "strang4",
        "dt": 0.04,
        "fss_lmax": "N-1 (full spectrum)",
        "collapse_n_min": int(collapse_n_min),
        "bootstrap": int(bootstrap),
    },
    "production_job_count": len(jobs),
    "production_jobs": jobs,
    "analysis_job": {
        "job_id": analyze_id,
        "name": "dqcp_fss_analyze",
        "dependency": "afterok:" + dep,
        "dependency_count": len(jobs),
        "collapse_n_min": int(collapse_n_min),
        "bootstrap": int(bootstrap),
    },
}
Path(receipt_path).write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
PY

echo "ANALYZE_JOB=${ANALYZE_ID} (dependency=afterok on ${#IDS[@]} jobs)"
echo "RECEIPT=${OUT}/submission_receipt.json"
