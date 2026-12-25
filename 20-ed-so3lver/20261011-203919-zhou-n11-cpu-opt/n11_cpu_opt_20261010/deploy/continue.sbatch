#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=7-00:00:00
#SBATCH --acctg-freq=task=30
#SBATCH --job-name=N11_CPUOpt_Validated_Resume
#SBATCH --output=/nfs/work/researcher/Zhou005_N11CPUOpt_20261010/logs/continuation-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou005_N11CPUOpt_20261010/logs/continuation-%j.err
set -euo pipefail
source /nfs/work/researcher/Zhou005_N11CPUOpt_20261010/deploy/environment.sh
cd "$ROOT"
sha256sum -c continuation_deployment.sha256
exec 9>"$ROOT/receipts/continuation.lock"
flock -n 9 || exit 73
exec "$PYTHON" "$ROOT/deploy/resource_monitor.py" --physical-cores 256 --rss-cap-gib 345 --output "$ROOT/telemetry/job-$SLURM_JOB_ID" --job-id "$SLURM_JOB_ID" --interval 5 --slurm-interval 30 -- bash "$ROOT/deploy/continue.sh" "$1"
