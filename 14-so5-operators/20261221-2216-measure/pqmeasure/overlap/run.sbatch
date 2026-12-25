#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --job-name=pqoverlap
#SBATCH --no-requeue
#SBATCH --output=pqmeasure/overlap/%j.log
#SBATCH --error=pqmeasure/overlap/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
base=pqmeasure/overlap
src=$base/$1
out=$base/job-$SLURM_JOB_ID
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
    g++ --version | head -1
    opts=(-std=c++17 -O3 -Wall -Wextra -ffp-contract=off -march=znver3)
    core=core/backend
    mkdir "$out/candidate"
    cp "$core"/{sampler.cpp,layer_guard.hpp} "$src"/backend/{transport.cpp,blas_lapack.hpp} "$out/candidate/"
    g++ "${opts[@]}" -c "$core/io.cpp" -o "$out/io.o"
    g++ "${opts[@]}" -c "$core/quadrature.cpp" -o "$out/layer.o"
    build(){
        local name=$1 dir=$2
        shift 2
        g++ "${opts[@]}" "$@" -I"$dir" -I"$core" "$src/replay.cpp" "$dir"/{sampler,transport}.cpp \
            "$out"/{io,layer}.o -Wl,--wrap=dqcp_v2_local_pass -lcrypto -ldl -o "$out/$name"
    }
    build ref "$core"
    build fast "$out/candidate" -DDQCP_OVERLAP_AUDIT -DDQCP_OVERLAP_SCREEN=1
    build shadow "$out/candidate" -DDQCP_OVERLAP_AUDIT -DDQCP_OVERLAP_SCREEN=2
    (cd "$out" && sha256sum ref fast shadow > binaries && sha256sum -c --quiet binaries)
else
    [[ "$SLURMD_NODENAME" =~ ^example-node-384-[01]$ && "$3" =~ ^[0-9]+$ ]]
    bin=$base/job-$3
    cmp "$out/lock" "$bin/lock"
    (cd "$bin" && sha256sum -c --quiet binaries)
    srun -n1 -c1 --cpu-bind=cores "$py" -B "$src/verify.py" "$bin" "$blas"
    (cd "$out" && sha256sum *.json sealed/* lock > seal && sha256sum --check --quiet seal)
fi
sha256sum -c --quiet "$src/LOCK.sha256"
echo COMPLETE
