#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=3G
#SBATCH --time=00:05:00
#SBATCH --job-name=orbit-rb
#SBATCH --no-requeue
#SBATCH --output=orbit_rb/%j.log
#SBATCH --error=orbit_rb/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=orbit_rb/$1
out=orbit_rb/job-$SLURM_JOB_ID
mkdir "$out" "$out/sealed"
echo "$2  $src/LOCK.sha256" | sha256sum -c --quiet
sha256sum -c --quiet "$src/LOCK.sha256"
source p03/cluster/env.sh
export PYTHONPATH="$root/core"
unset OPENBLAS_CORETYPE
echo "$SLURMD_NODENAME"
sha256sum "$blas"
cp "$src/LOCK.sha256" "$out/lock"
if [[ "$3" == build ]]; then
    [[ "$SLURMD_NODENAME" == xeon8488c-1536-0 ]]
    obj=evenfield/job-43289/original-objects
    g++ --version | head -1
    g++ -std=c++17 -O3 -Wall -Wextra -ffp-contract=off -march=znver3 -Icore/backend \
        "$src/orbit.cpp" "$obj"/{greens,io,observables,layer,spin,transport}.o \
        -lcrypto -lquadmath -ldl -o "$out/orbit"
    (cd "$out" && sha256sum orbit > binaries && sha256sum -c --quiet binaries)
else
    [[ "$SLURMD_NODENAME" =~ ^example-node-384-[0134]$ && "$3" =~ ^[0-9]+$ ]]
    bin=orbit_rb/job-$3
    cmp "$out/lock" "$bin/lock"
    (cd "$bin" && sha256sum -c --quiet binaries)
    srun -n1 -c1 --cpu-bind=cores "$py" -B "$src/check.py" "$bin/orbit" "$blas"
    (cd "$out" && sha256sum *.json sealed/*/* lock > seal && sha256sum --check --quiet seal)
fi
sha256sum -c --quiet "$src/LOCK.sha256"
echo COMPLETE
