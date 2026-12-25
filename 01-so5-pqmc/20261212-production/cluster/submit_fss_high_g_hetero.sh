#!/bin/bash
set -euo pipefail

SRC_V4="${PQMC_WORKDIR_V4:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal}"
SRC_V3="${PQMC_WORKDIR_V3:-/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal_v3}"
PY="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
BASE_OUT="${SRC_V4}/campaigns/fss_production"
OUT="${PQMC_HIGHG_OUT:-${SRC_V4}/campaigns/fss_high_g_n12_32}"
BASE_ANALYZE_JOB="${PQMC_BASE_ANALYZE_JOB:-22848}"
EXTRA_GS=(1.65 1.9 2.2 2.6 3.1 3.6)

CHAINS=256
WARMUP=250
SWEEPS=800
BATCH_SWEEPS=50
C_THETA=2.4

test -f "${SRC_V4}/cpp_cpu/libdqcp_cpu.so"
test -f "${SRC_V3}/cpp_cpu/libdqcp_cpu.so"
test -f "${SRC_V3}/cpp_cpu/libquadmath.so.0"
mkdir -p "${OUT}/logs" "${OUT}/combined_reports"

EXTRA_FLAGS=()
for g in "${EXTRA_GS[@]}"; do
    EXTRA_FLAGS+=(--extra-g "${g}")
done

IDS=()
PAIRS=()
RECEIPT_SH=$(mktemp "${OUT}/submission_commands.XXXXXX")
trap 'rm -f "${RECEIPT_SH}"' EXIT
printf '#!/bin/bash\nset -euo pipefail\n# Generated at %s\n' "$(date -Is)" > "${RECEIPT_SH}"

# 1. Medium/Large N (32, 24) -> x86-64-v4 pool (xeon8474c, xeon8488c, epyc9755), 96 physical cores, 256 chains
for n in 32 24; do
    for g in "${EXTRA_GS[@]}"; do
        tid="N${n}_g${g}_strang4_dt0.04"
        ARGS=(
            --suite fss_pilot "${EXTRA_FLAGS[@]}"
            --workers 96 --chains "${CHAINS}" --warmup "${WARMUP}"
            --sweeps "${SWEEPS}" --batch-sweeps "${BATCH_SWEEPS}"
            --shard-count 1 --c-theta "${C_THETA}" --out-dir "${OUT}"
            --only-task "${tid}"
        )
        raw_jid=$(PQMC_WORKDIR="${SRC_V4}" PQMC_PYTHON="${PY}" sbatch --parsable \
            --constraint="xeon8474c|xeon8488c|epyc9755" \
            --cpus-per-task=96 --mem=100G --time=12:00:00 \
            --job-name="hg_v4_${tid}" \
            --output="${OUT}/logs/%j_%x.out" --error="${OUT}/logs/%j_%x.err" \
            "${SRC_V4}/cluster/anycpu_fss_g_cal.sbatch" "${ARGS[@]}")
        jid="${raw_jid%%;*}"
        [[ "${jid}" =~ ^[0-9]+$ ]] || { echo "ERROR bad jid: ${raw_jid}" >&2; exit 1; }
        IDS+=("${jid}")
        PAIRS+=("${jid}:${tid}:v4:96")
        printf '# job=%s task=%s arch=v4 workers=96\n' "${jid}" "${tid}" >> "${RECEIPT_SH}"
        printf '%s [v4/96c] %s\n' "${jid}" "${tid}"
    done
done

# 2. Small N (20, 16, 12) -> epyc7j13-256-[0-2] (x86-64-v3), 128 physical cores, 256 chains
for n in 20 16 12; do
    for g in "${EXTRA_GS[@]}"; do
        tid="N${n}_g${g}_strang4_dt0.04"
        ARGS=(
            --suite fss_pilot "${EXTRA_FLAGS[@]}"
            --workers 128 --chains "${CHAINS}" --warmup "${WARMUP}"
            --sweeps "${SWEEPS}" --batch-sweeps "${BATCH_SWEEPS}"
            --shard-count 1 --c-theta "${C_THETA}" --out-dir "${OUT}"
            --only-task "${tid}"
        )
        raw_jid=$(PQMC_WORKDIR="${SRC_V3}" PQMC_PYTHON="${PY}" sbatch --parsable \
            --constraint="epyc7j13" \
            --cpus-per-task=128 --mem=80G --time=06:00:00 \
            --job-name="hg_v3_${tid}" \
            --output="${OUT}/logs/%j_%x.out" --error="${OUT}/logs/%j_%x.err" \
            "${SRC_V3}/cluster/anycpu_fss_g_cal.sbatch" "${ARGS[@]}")
        jid="${raw_jid%%;*}"
        [[ "${jid}" =~ ^[0-9]+$ ]] || { echo "ERROR bad jid: ${raw_jid}" >&2; exit 1; }
        IDS+=("${jid}")
        PAIRS+=("${jid}:${tid}:v3:128")
        printf '# job=%s task=%s arch=v3 workers=128\n' "${jid}" "${tid}" >> "${RECEIPT_SH}"
        printf '%s [v3/128c] %s\n' "${jid}" "${tid}"
    done
done

[[ "${#IDS[@]}" -eq 30 ]] || { echo "ERROR expected 30 jobs, got ${#IDS[@]}" >&2; exit 1; }
DEP=$(IFS=:; echo "${IDS[*]}")

# 3. High-g standalone/interim analysis job (depends ONLY on the 30 high-g jobs)
raw_hg=$(sbatch --parsable \
    --partition=normal --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=32G --time=02:00:00 \
    --dependency="afterok:${DEP}" \
    --job-name="dqcp_highg_analyze" \
    --output="${OUT}/logs/%j_highg_analyze.out" --error="${OUT}/logs/%j_highg_analyze.err" \
    --wrap="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; cd ${SRC_V4} && ${PY} -u cluster/analyze_fss_combined.py --base-dir ${BASE_OUT} --extra-dir ${OUT} --out-dir ${OUT}/interim_reports --expect-extra 30 --expect-base 0 --collapse-n-min 16 --bootstrap 200")
HG_AID="${raw_hg%%;*}"
[[ "${HG_AID}" =~ ^[0-9]+$ ]] || { echo "ERROR bad highg analyze jid: ${raw_hg}" >&2; exit 1; }

# 4. Full 90-point combined analysis job (depends on all 30 high-g jobs AND base 22848)
raw_all=$(sbatch --parsable \
    --partition=normal --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=32G --time=02:00:00 \
    --dependency="afterok:${DEP}:${BASE_ANALYZE_JOB}" \
    --job-name="dqcp_all90_analyze" \
    --output="${OUT}/logs/%j_all90_analyze.out" --error="${OUT}/logs/%j_all90_analyze.err" \
    --wrap="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1; cd ${SRC_V4} && ${PY} -u cluster/analyze_fss_combined.py --base-dir ${BASE_OUT} --extra-dir ${OUT} --out-dir ${OUT}/combined_reports --expect-extra 30 --expect-base 60 --collapse-n-min 16 --bootstrap 200")
ALL_AID="${raw_all%%;*}"
[[ "${ALL_AID}" =~ ^[0-9]+$ ]] || { echo "ERROR bad all90 analyze jid: ${raw_all}" >&2; exit 1; }

chmod +x "${RECEIPT_SH}"
mv -f "${RECEIPT_SH}" "${OUT}/submission_commands.sh"
trap - EXIT

"${PY}" - "${OUT}/submission_receipt.json" "${SRC_V4}" "${SRC_V3}" "${OUT}" "${BASE_OUT}" \
    "${HG_AID}" "${ALL_AID}" "${DEP}" "${BASE_ANALYZE_JOB}" "${PAIRS[@]}" <<'PY'
import datetime, json, sys
from pathlib import Path

receipt_path, v4, v3, out, base_out, hg_aid, all_aid, dep, base_aid, *pairs = sys.argv[1:]
jobs = []
for item in pairs:
    jid, tid, arch, workers = item.split(":")
    jobs.append({"job_id": jid, "task_id": tid, "arch": arch, "workers": int(workers)})

payload = {
    "campaign": "fss_high_g_n12_32_hetero",
    "submitted_at": datetime.datetime.now().astimezone().isoformat(),
    "cluster": "ResearchCluster",
    "partition": "normal",
    "remote_workdir_v4": v4,
    "remote_workdir_v3": v3,
    "remote_out_dir": out,
    "base_production_dir": base_out,
    "extra_g": [1.65, 1.9, 2.2, 2.6, 3.1, 3.6],
    "sizes_v4_96c": [32, 24],
    "sizes_v3_7j13_128c": [20, 16, 12],
    "sampling": {
        "chains": 256,
        "warmup": 250,
        "sweeps": 800,
        "batch_sweeps": 50,
        "c_theta": 2.4,
        "dt": 0.04,
        "propagator": "strang4",
        "fss_lmax": "N-1 (full spectrum)",
        "mode": "unsharded",
    },
    "production_job_count": len(jobs),
    "production_jobs": jobs,
    "interim_analysis_job": {
        "job_id": hg_aid,
        "name": "dqcp_highg_analyze",
        "dependency": "afterok:" + dep,
        "dependency_count": len(jobs),
    },
    "combined_90_analysis_job": {
        "job_id": all_aid,
        "name": "dqcp_all90_analyze",
        "dependency": f"afterok:{dep}:{base_aid}",
        "dependency_count": len(jobs) + 1,
    },
}
Path(receipt_path).write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
PY

echo "HIGHG_ANALYZE_JOB=${HG_AID} (afterok on 30 high-g jobs)"
echo "ALL90_ANALYZE_JOB=${ALL_AID} (afterok on 30 high-g jobs + ${BASE_ANALYZE_JOB})"
echo "RECEIPT=${OUT}/submission_receipt.json"
