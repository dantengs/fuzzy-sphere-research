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
#SBATCH --job-name=Zhou005_N12K40_KK_OPE
#SBATCH --output=/nfs/work/researcher/Zhou005_N12Deeper_20261010/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou005_N12Deeper_20261010/results/slurm-%j.err
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Deeper_20261010/deploy/environment.sh
cd "$ROOT"
sha256sum -c deployment.sha256
"$PYTHON" deploy/preflight.py "$ROOT"
exec 9>"$ROOT/run.lock"
flock -n 9 || exit 73
lscpu > "$ROOT/receipts/lscpu-${SLURM_JOB_ID}.txt"
scontrol show job "$SLURM_JOB_ID" > "$ROOT/receipts/allocation-${SLURM_JOB_ID}.txt"
exec "$PYTHON" "$ROOT/deploy/resource_monitor.py" --physical-cores 96 --rss-cap-gib 1350 \
    --output "$ROOT/telemetry/job-${SLURM_JOB_ID}" --job-id "$SLURM_JOB_ID" \
    --interval 5 --slurm-interval 30 -- bash "$ROOT/deploy/run_pipeline.sh"
