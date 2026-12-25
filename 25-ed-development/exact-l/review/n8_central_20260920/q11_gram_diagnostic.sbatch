#!/bin/bash
#SBATCH --job-name=n8-q11-gram-diagnostic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=128G
#SBATCH --time=00:15:00
#SBATCH --exclude=example-node-384-0
#SBATCH --output=q11-gram-%j.out
#SBATCH --error=q11-gram-%j.err
set -euo pipefail
[[ $# -eq 2 && ${SLURM_CPUS_PER_TASK:-0} -eq 8 ]]
DIAGNOSTIC=$(realpath -e "$1")
OUTPUT=$(realpath -m "$2")
[[ ! -e "$OUTPUT" ]]
mkdir "$OUTPUT"
BASE=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
DEPLOY=$BASE/deployments/n8-gemini-gpt-20260920-central-b
LEGACY=$BASE/baselines/pre_kimi_q11_snapshot_20260920
source "$DEPLOY/cluster_n8/deployment_identity.sh"
n8_verify_deployment_identity "$DEPLOY" "$OUTPUT"
export N8_DIAGNOSTIC_DEPLOY="$DEPLOY" N8_CLUSTER_NAME=cluster-example
N8_SLURM_CONFIG_CLUSTER=$(scontrol show config | awk -F= '/^[[:space:]]*ClusterName[[:space:]]*=/ {gsub(/[[:space:]]/, "", $2); print tolower($2); exit}')
export N8_SLURM_CONFIG_CLUSTER
[[ "$N8_SLURM_CONFIG_CLUSTER" == bootstrapcluster && "${SLURM_CLUSTER_NAME,,}" == bootstrapcluster ]]
export JULIA_DEPOT_PATH="$OUTPUT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --exact --nodes=1 --ntasks=1 --cpus-per-task=8 --cpu-bind=cores \
 python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUTPUT/telemetry" --cpus 8 -- \
 /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --threads=8 --gcthreads=1 \
 --project="$LEGACY" "$DIAGNOSTIC" "--legacy-root=$LEGACY" "--outdir=$OUTPUT/export"
