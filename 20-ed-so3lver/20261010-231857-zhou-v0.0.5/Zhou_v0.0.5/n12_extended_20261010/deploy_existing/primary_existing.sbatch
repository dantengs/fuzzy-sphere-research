#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --acctg-freq=task=30
#SBATCH --job-name=Zhou005_N12_PrimaryExisting
#SBATCH --output=/nfs/work/researcher/Zhou005_N12Extended_20261010/results/primary-existing-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou005_N12Extended_20261010/results/primary-existing-%j.err
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Extended_20261010/deploy/environment.sh
cd "$ROOT"
sha256sum -c deployment.sha256
sha256sum -c deploy_existing/manifest.sha256
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
exec "$PYTHON" deploy/resource_monitor.py \
 --physical-cores 1 --rss-cap-gib 7 --output "$ROOT/telemetry/primary-existing-${SLURM_JOB_ID}" \
 --job-id "$SLURM_JOB_ID" --interval 5 --slurm-interval 30 \
 -- "$PYTHON" deploy/physical_affinity.py 1 "$PYTHON" primary/primary_analysis.py \
 --post "$ROOT/inputs/full_post" --current "$ROOT/inputs/current_kk" \
 --audit "$ROOT/inputs/complete_independent_audit.json" \
 --N 12 --g 1.0092383457693275 --output "$ROOT/results/primary_existing_${SLURM_JOB_ID}"
