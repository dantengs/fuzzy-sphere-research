#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --exclude=example-node-384-[2,4]
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --no-requeue
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --job-name=legacy12
#SBATCH --output=%j.out
#SBATCH --error=%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221/legacy12
[[ "$SLURM_JOB_NODELIST" =~ ^example-node-384-[013]$ && "$SLURM_CPUS_PER_TASK" == 1 ]]
[[ "${SLURM_RESTART_COUNT:-0}" == 0 && "$1" =~ ^[a-f0-9]{64}$ ]]
mkdir once
py=/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
unset PYTHONPATH
verify() {
    printf '%s  inputs.sha256\n' "$1" | sha256sum -c --quiet -
    sha256sum -c --quiet inputs.sha256
    for key in source archive; do
        name=$(jq -r --arg k "$key" '.project+"/"+.[$k]' plan.json)
        hash=$(jq -r --arg k "$key" '.[$k+"_sha256"]' plan.json)
        printf '%s  %s\n' "$hash" "$name" | sha256sum -c --quiet -
    done
}
verify "$1"
printf '%s\n' "$1" > contract
date -u +%FT%TZ
hostname
grep Cpus_allowed_list /proc/self/status
src=$(jq -r '.project+"/"+.archive' plan.json)
jq -c -f fields.jq "$src" | "$py" -I -B replay.py
verify "$1"
sha256sum inputs.sha256 contract result.json > seal
chmod 400 contract result.json seal
sha256sum --quiet -c seal
sha256sum seal
date -u +%FT%TZ
