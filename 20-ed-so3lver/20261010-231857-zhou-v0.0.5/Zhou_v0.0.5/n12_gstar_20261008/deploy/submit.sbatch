#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=1450G
#SBATCH --time=7-00:00:00
#SBATCH --acctg-freq=task=30
#SBATCH --job-name=Zhou005_N12Gstar_KK_OPE
#SBATCH --output=/nfs/work/researcher/Zhou005_N12Gstar_20261008/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou005_N12Gstar_20261008/results/slurm-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N12Gstar_20261008
cd "$ROOT"
sha256sum -c deployment.sha256
exec 9>"$ROOT/run.lock"
flock -n 9 || exit 73
exec /cluster/releases/current/software/python/3.13.15/bin/python3 "$ROOT/deploy/resource_monitor.py" \
 --physical-cores 96 --rss-cap-gib 1350 --output "$ROOT/telemetry/job-${SLURM_JOB_ID}" \
 --job-id "$SLURM_JOB_ID" --interval 5 --slurm-interval 30 -- bash "$ROOT/deploy/run_pipeline.sh"
