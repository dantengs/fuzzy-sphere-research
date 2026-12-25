#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --acctg-freq=task=30
#SBATCH --job-name=Zhou005_N12_PrimaryAudit
#SBATCH --output=/nfs/work/researcher/Zhou005_N12Extended_20261010/results/primary-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou005_N12Extended_20261010/results/primary-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N12Extended_20261010
cd "$ROOT"
sha256sum -c deployment.sha256
exec 9>"$ROOT/receipts/primary-run.lock"
flock -n 9 || exit 73
exec /cluster/releases/current/software/python/3.13.15/bin/python3 deploy/resource_monitor.py \
 --physical-cores 1 --rss-cap-gib 7 --output "$ROOT/telemetry/primary-${SLURM_JOB_ID}" \
 --job-id "$SLURM_JOB_ID" --interval 5 --slurm-interval 30 -- bash deploy/run_primary.sh
