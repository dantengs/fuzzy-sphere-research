#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=2048M
#SBATCH --time=00:15:00
#SBATCH --job-name=E-fixed
#SBATCH --no-requeue
#SBATCH --output=estats/replay/%j.log
#SBATCH --error=estats/replay/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
base=estats/replay
src=$base/v1
test "$SLURM_CPUS_PER_TASK" = 1
test "$SLURM_JOB_PARTITION" = normal
echo "$2  $src/LOCK.sha256" | sha256sum --check --quiet
sha256sum --check --quiet "$src/LOCK.sha256"
source p03/cluster/env.sh
export PYTHONPATH="$root/core:$root/p03:$root/p07/audit:$root/estats/v1"
unset OPENBLAS_CORETYPE
case "$1" in
  select)
    srun --cpu-bind=cores "$py" -B "$src/replay.py" select
    ;;
  replay)
    [[ "$3" =~ ^[0-9]+$ && "$4" =~ ^[a-f0-9]{64}$ ]]
    (cd "$base/job-$3" && sha256sum --check --quiet seal)
    srun --cpu-bind=cores "$py" -B "$src/replay.py" replay "$blas" "$3" "$4"
    ;;
  *) exit 64 ;;
esac
sha256sum --check --quiet "$src/LOCK.sha256"
cd "$base/job-$SLURM_JOB_ID"
set -C
sha256sum *.json sealed/*.json > seal
sha256sum --check --quiet seal
chmod 400 *.json sealed/*.json seal
chmod 500 sealed .
echo COMPLETE
