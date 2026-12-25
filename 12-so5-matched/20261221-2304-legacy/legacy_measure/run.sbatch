#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=2G
#SBATCH --time=00:03:00
#SBATCH --job-name=legacy-measure
#SBATCH --no-requeue
#SBATCH --output=legacy_measure/%j.log
#SBATCH --error=legacy_measure/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=legacy_measure/$1
out=legacy_measure/job-$SLURM_JOB_ID
mkdir "$out" "$out/sealed"
echo "$2  $src/LOCK.sha256" | sha256sum -c --quiet
sha256sum -c --quiet "$src/LOCK.sha256"
source p03/cluster/env.sh
export PYTHONPATH="$root/core"
export PYTHONPYCACHEPREFIX="$root/$out/unused_cache"
unset OPENBLAS_CORETYPE
echo "$SLURMD_NODENAME"
cp "$src/LOCK.sha256" "$out/lock"
srun -n1 -c1 --cpu-bind=cores "$py" -B "$src/check.py" "$out" "$3"
sha256sum -c --quiet "$src/LOCK.sha256"
(cd "$out" && sha256sum checks.json sealed/* lock > seal && sha256sum --check --quiet seal)
echo COMPLETE
