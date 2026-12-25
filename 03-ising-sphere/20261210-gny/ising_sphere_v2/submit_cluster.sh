#!/bin/bash
set -euo pipefail

WORKDIR=/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2
OUT_DIR=${WORKDIR}/results/cluster_epyc9755
mkdir -p "${OUT_DIR}/logs" "${OUT_DIR}/tasks"
cd "${WORKDIR}"

EXCL="epyc7j13-256-0,epyc7j13-256-1,epyc7j13-256-2,xeon8474c-512-0,xeon8474c-512-1,xeon8488c-1536-0"

J0=$(sbatch --parsable --exclude="${EXCL}" --job-name=ising_v2_s0 \
  --output="${OUT_DIR}/logs/shard0_%j.out" --error="${OUT_DIR}/logs/shard0_%j.err" \
  --export="ALL,ISING_WORKDIR=${WORKDIR},ISING_OUT_DIR=${OUT_DIR},SHARD_ID=0,NUM_SHARDS=3" \
  ising_sphere_v2/cluster_shard.sbatch)

J1=$(sbatch --parsable --exclude="${EXCL}" --job-name=ising_v2_s1 \
  --output="${OUT_DIR}/logs/shard1_%j.out" --error="${OUT_DIR}/logs/shard1_%j.err" \
  --export="ALL,ISING_WORKDIR=${WORKDIR},ISING_OUT_DIR=${OUT_DIR},SHARD_ID=1,NUM_SHARDS=3" \
  ising_sphere_v2/cluster_shard.sbatch)

J2=$(sbatch --parsable --exclude="${EXCL}" --job-name=ising_v2_s2 \
  --output="${OUT_DIR}/logs/shard2_%j.out" --error="${OUT_DIR}/logs/shard2_%j.err" \
  --export="ALL,ISING_WORKDIR=${WORKDIR},ISING_OUT_DIR=${OUT_DIR},SHARD_ID=2,NUM_SHARDS=3" \
  ising_sphere_v2/cluster_shard.sbatch)

JA=$(sbatch --parsable --partition=normal --dependency="afterok:${J0}:${J1}:${J2}" \
  --job-name=ising_v2_analyze --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=32G --time=00:30:00 \
  --output="${OUT_DIR}/logs/analyze_%j.out" --error="${OUT_DIR}/logs/analyze_%j.err" \
  --wrap="export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1; cd ${WORKDIR} && /nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python -u -B -m ising_sphere_v2.analyze_cluster_campaign --out-dir ${OUT_DIR}")

echo "SUBMITTED_JOBS: J0=${J0} J1=${J1} J2=${J2} JA=${JA}"
cat > "${OUT_DIR}/submission_receipt.json" <<EOF
{
  "workdir": "${WORKDIR}",
  "out_dir": "${OUT_DIR}",
  "shard_jobs": [${J0}, ${J1}, ${J2}],
  "analyze_job": ${JA}
}
EOF
sleep 3
squeue -u researcher -o "%10i %10P %18j %10T %8M %6D %R"
