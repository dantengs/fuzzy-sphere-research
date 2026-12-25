#!/bin/bash
#SBATCH --job-name=n8-l2b-all-spaces
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --exclude=example-node-384-0
#SBATCH --output=l2b-all-%j.out
#SBATCH --error=l2b-all-%j.err
set -euo pipefail
[[ $# -eq 2 && ${SLURM_CPUS_PER_TASK:-0} -eq 8 ]]
DEPLOY=$(realpath -e "$1")
DRIVER=$(realpath -e "$2")
BASE=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-l2b
OUTPUT="$BASE/test_${SLURM_JOB_ID}"
mkdir "$OUTPUT"
source "$DEPLOY/cluster_n8/deployment_identity.sh"
n8_verify_deployment_identity "$DEPLOY" "$OUTPUT"
N8_SLURM_CONFIG_CLUSTER=$(scontrol show config | awk -F= '/^[[:space:]]*ClusterName[[:space:]]*=/ {gsub(/[[:space:]]/, "", $2); print tolower($2); exit}')
[[ "$N8_SLURM_CONFIG_CLUSTER" == bootstrapcluster && "${SLURM_CLUSTER_NAME,,}" == bootstrapcluster ]]
sha256sum "$DRIVER" > "$OUTPUT/driver.sha256"
export JULIA_DEPOT_PATH="$OUTPUT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --exact --nodes=1 --ntasks=1 --cpus-per-task=8 --cpu-bind=cores \
 python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUTPUT/telemetry" --cpus 8 -- \
 /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --threads=8 --gcthreads=1 \
 --project="$DEPLOY" "$DRIVER" "$DEPLOY" "$OUTPUT"
