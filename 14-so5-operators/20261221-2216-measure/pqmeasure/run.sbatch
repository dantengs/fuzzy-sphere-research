#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:12:00
#SBATCH --job-name=pqmeasure
#SBATCH --no-requeue
#SBATCH --output=pqmeasure/%j.log
#SBATCH --error=pqmeasure/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=pqmeasure/$1
phase=$2
out=pqmeasure/job-$SLURM_JOB_ID
mkdir "$out" "$out/sealed"
echo "$3  $src/LOCK.sha256" | sha256sum -c --quiet
sha256sum -c --quiet "$src/LOCK.sha256"
source p03/cluster/env.sh
export PYTHONPATH="$root/core:$root/p03:$root/p07/audit"
unset OPENBLAS_CORETYPE
[[ "$phase" == profile || "$phase" == test ]]
echo "$SLURMD_NODENAME $phase"
sha256sum "$blas"
cp "$src/LOCK.sha256" "$out/lock"
if [[ "$4" != build ]]; then
    [[ "$SLURMD_NODENAME" =~ ^example-node-384-[01]$ && "$4" =~ ^[0-9]+$ ]]
    bin=pqmeasure/job-$4
    cmp "$out/lock" "$bin/lock"
    (cd "$bin" && sha256sum -c --quiet binaries)
    ln -s "$root/$bin/ref" "$out/ref"
    if [[ "$phase" == test ]]; then
        ln -s "$root/$bin/fast" "$out/fast"
        ln -s "$root/$bin/shadow" "$out/shadow"
    fi
    srun -n1 -c1 --cpu-bind=cores "$py" -B "$src/verify.py" "$phase" "$blas"
    sha256sum -c --quiet "$src/LOCK.sha256"
    (cd "$out" && sha256sum *.json sealed/*/* lock > seal && sha256sum --check --quiet seal)
    echo COMPLETE
    exit
fi
[[ "$SLURMD_NODENAME" == xeon8488c-1536-0 ]]
g++ --version | head -1
opts=(-std=c++17 -O3 -Wall -Wextra -ffp-contract=off)
core=core/backend
build(){
    local unit=$1 source=$2
    shift 2
    g++ "${opts[@]}" "$@" -I"$core" -c "$source" -o "$out/$unit.o"
}
build layer "$core/quadrature.cpp"
build spin "$core/spin.cpp"
build io "$core/io.cpp"
build ref-bench "$src/bench.cpp"
build ref-green "$core/greens.cpp"
build ref-path "$core/transport.cpp"
link(){
    g++ "$out"/{layer,spin,io}.o "$out/$1-bench.o" "$out/$1-green.o" "$out/$2-path.o" \
        -o "$out/$2" -lcrypto -lquadmath -ldl
    sha256sum "$out/$2"
}
link ref ref
if [[ "$phase" == test ]]; then
    build fast-bench "$src/bench.cpp" -I"$src/backend"
    build fast-green "$src/backend/greens.cpp"
    build fast-path "$src/backend/transport.cpp"
    build shadow-bench "$src/bench.cpp" -I"$src/backend" -DDQCP_R_SCREEN=2
    build shadow-green "$src/backend/greens.cpp" -DDQCP_R_SCREEN=2
    build shadow-path "$src/backend/transport.cpp" -DDQCP_R_SCREEN=2
    link fast fast
    link shadow shadow
fi
sha256sum -c --quiet "$src/LOCK.sha256"
(cd "$out" && if [[ "$phase" == test ]]; then sha256sum ref fast shadow; else sha256sum ref; fi > binaries && sha256sum -c --quiet binaries)
echo COMPLETE
