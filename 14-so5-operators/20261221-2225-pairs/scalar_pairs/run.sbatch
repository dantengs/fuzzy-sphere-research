#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:08:00
#SBATCH --job-name=scalar-pairs
#SBATCH --no-requeue
#SBATCH --output=scalar_pairs/%j.log
#SBATCH --error=scalar_pairs/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=scalar_pairs/$1
out=scalar_pairs/job-$SLURM_JOB_ID
mkdir "$out" "$out/sealed"
echo "$2  $src/LOCK.sha256" | sha256sum -c --quiet
sha256sum -c --quiet "$src/LOCK.sha256"
source p03/cluster/env.sh
export PYTHONPATH="$root/core:$root/p03:$root/p07/audit"
unset OPENBLAS_CORETYPE
echo "$SLURMD_NODENAME"
sha256sum "$blas"
cp "$src/LOCK.sha256" "$out/lock"
if [[ "$3" == build ]]; then
    [[ "$SLURMD_NODENAME" == xeon8488c-1536-0 ]]
    g++ --version | head -1
    make -C "$src" BACKEND="$root/core/backend" OUTPUT="$root/$out/scalar_pairs" ARCH_FLAGS=-march=znver3
    (cd "$out" && sha256sum scalar_pairs > binary && sha256sum -c --quiet binary)
else
    [[ "$SLURMD_NODENAME" =~ ^example-node-384-[01]$ && "$3" =~ ^[0-9]+$ ]]
    bin=scalar_pairs/job-$3
    cmp "$out/lock" "$bin/lock"
    (cd "$bin" && sha256sum -c --quiet binary)
    srun -n1 -c1 --cpu-bind=cores "$py" -B "$src/audit.py" "$bin/scalar_pairs" "$blas"
    (cd "$out" && sha256sum *.json sealed/* lock > seal && sha256sum --check --quiet seal)
fi
sha256sum -c --quiet "$src/LOCK.sha256"
echo COMPLETE
