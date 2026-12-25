#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=7-00:00:00
#SBATCH --acctg-freq=task=30
#SBATCH --job-name=Zhou005_N11_FullKK_HighOPE
#SBATCH --output=/nfs/work/researcher/Zhou005_N11Complete_20261010/results/production-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou005_N11Complete_20261010/results/production-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N11Complete_20261010
cd "$ROOT"
sha256sum -c production_deployment.sha256
exec 9>"$ROOT/receipts/production-run.lock"
flock -n 9 || exit 73
exec /cluster/releases/current/software/python/3.13.15/bin/python3 "$ROOT/deploy/resource_monitor.py" \
 --physical-cores 256 --rss-cap-gib 345 --output "$ROOT/telemetry/job-${SLURM_JOB_ID}" \
 --job-id "$SLURM_JOB_ID" --interval 5 --slurm-interval 30 -- bash "$ROOT/deploy/run_production.sh"
