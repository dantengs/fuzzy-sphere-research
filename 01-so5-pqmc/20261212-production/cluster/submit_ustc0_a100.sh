#!/usr/bin/env bash
set -euo pipefail

# USTC0 HTCondor (hep_sub) submission helper for CPU-aligned A100-PCIE-40GB FP64 GPU jobs.
# Target queue: -g lqcdgpu, 1x A100-40GB per job (2 idle cards on gpu003/gpu004 -> 0 queue).

WORKDIR="${WORKDIR:-/ustcfs3/lqcd/thshen/DQCP_PQMC_20261202}"
PYTHON_BIN="${PYTHON_BIN:-/home/researcher/miniconda3/bin/python}"
OUTDIR="${OUTDIR:-${WORKDIR}/results/ustc0_a100_campaign}"
LOGDIR="${OUTDIR}/logs"
mkdir -p "${LOGDIR}"

write_job_script() {
    local script_path="$1"
    local body="$2"
    cat > "${script_path}" <<EOF
#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export PYTHONUNBUFFERED=1

cd "${WORKDIR}"
echo "=== HOST: \$(hostname) | DATE: \$(date -Is) | CUDA_VISIBLE_DEVICES=\${CUDA_VISIBLE_DEVICES:-unset} ==="
nvidia-smi
${body}
echo "=== COMPLETED: \$(date -Is) ==="
EOF
    chmod +x "${script_path}"
}

MODE="${1:-preflight}"

case "${MODE}" in
    preflight)
        SCRIPT="${LOGDIR}/job_a100_preflight.sh"
        write_job_script "${SCRIPT}" \
            "${PYTHON_BIN} -m unittest so5_sphere_qmc.test_torch_gpu so5_sphere_qmc.test_torch_stability so5_sphere_qmc.test_projection_geometry -v
${PYTHON_BIN} -u cluster/run_ustc0_a100_campaign.py --suite throughput --require-fp64-gpu --chains 256 --chunk-chains 256 --out-dir \"${OUTDIR}\""
        hep_sub "${SCRIPT}" -g lqcdgpu -gpu 1 -cpu 4 -m 32768 -o "${LOGDIR}/preflight.out" -e "${LOGDIR}/preflight.err"
        ;;
    production)
        ED_NS="${ED_NS:-5,8,12}"
        LARGE_NS="${LARGE_NS:-16,24,32}"
        CHAINS="${CHAINS:-256}"
        CHUNK_CHAINS="${CHUNK_CHAINS:-256}"
        ED_WARMUP="${ED_WARMUP:-150}"
        ED_SWEEPS_DT04="${ED_SWEEPS_DT04:-300}"
        ED_SWEEPS_DT02="${ED_SWEEPS_DT02:-360}"
        LARGE_WARMUP="${LARGE_WARMUP:-120}"
        LARGE_SWEEPS_DT04="${LARGE_SWEEPS_DT04:-300}"

        SCRIPT1="${LOGDIR}/job_a100_n5_8_12_ed.sh"
        write_job_script "${SCRIPT1}" \
            "${PYTHON_BIN} -u cluster/run_ustc0_a100_campaign.py --suite n5_12_ed --only-n ${ED_NS} --require-fp64-gpu --chains ${CHAINS} --chunk-chains ${CHUNK_CHAINS} --warmup ${ED_WARMUP} --sweeps-dt04 ${ED_SWEEPS_DT04} --sweeps-dt02 ${ED_SWEEPS_DT02} --out-dir \"${OUTDIR}/n5_12_ed\""

        SCRIPT2="${LOGDIR}/job_a100_large_sphere.sh"
        write_job_script "${SCRIPT2}" \
            "${PYTHON_BIN} -u cluster/run_ustc0_a100_campaign.py --suite large_sphere --only-n ${LARGE_NS} --require-fp64-gpu --chains ${CHAINS} --chunk-chains ${CHUNK_CHAINS} --warmup ${LARGE_WARMUP} --sweeps-dt04 ${LARGE_SWEEPS_DT04} --out-dir \"${OUTDIR}/large_sphere\""

        hep_sub "${SCRIPT1}" -g lqcdgpu -gpu 1 -cpu 4 -m 32768 -o "${LOGDIR}/n5_8_12_ed.out" -e "${LOGDIR}/n5_8_12_ed.err"
        hep_sub "${SCRIPT2}" -g lqcdgpu -gpu 1 -cpu 4 -m 32768 -o "${LOGDIR}/large_sphere.out" -e "${LOGDIR}/large_sphere.err"
        ;;
    *)
        echo "Usage: $0 [preflight|production]" >&2
        exit 1
        ;;
esac
