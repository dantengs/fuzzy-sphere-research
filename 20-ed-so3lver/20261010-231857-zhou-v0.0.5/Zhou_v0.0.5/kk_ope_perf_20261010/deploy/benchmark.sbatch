#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --acctg-freq=task=30
#SBATCH --output=/nfs/work/researcher/Zhou005_KKOPE_Perf_20261010/results/bench-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou005_KKOPE_Perf_20261010/results/bench-%j.err
set -euo pipefail
source /nfs/work/researcher/Zhou005_KKOPE_Perf_20261010/deploy/environment.sh
label=${1:?node label required}
machine_cores=${2:?whole exclusive physical-core count required}
case "$label:$machine_cores:$(hostname -s)" in
  epyc:256:example-node-384-4|xeon:96:xeon8488c-1536-0) ;;
  *) echo Unexpected_benchmark_node >&2; exit 64;;
esac
cd "$ROOT"
sha256sum -c deployment.sha256
exec 9>"$ROOT/receipts/benchmark-$label.lock"
flock -n 9 || exit 73
lscpu > "$ROOT/receipts/lscpu-$label-$SLURM_JOB_ID.txt"
scontrol show job "$SLURM_JOB_ID" > "$ROOT/receipts/allocation-$label-$SLURM_JOB_ID.txt"
exec "$PYTHON" deploy/resource_monitor.py --physical-cores "$machine_cores" \
 --rss-cap-gib 120 --output "$ROOT/telemetry/$label-$SLURM_JOB_ID" \
 --job-id "$SLURM_JOB_ID" --interval 5 --slurm-interval 30 -- bash deploy/run_bench.sh "$label"
