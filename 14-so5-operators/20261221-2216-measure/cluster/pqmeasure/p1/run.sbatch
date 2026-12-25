#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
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
[[ "$SLURMD_NODENAME" =~ ^example-node-384-[234]$ ]]
[[ "$phase" == profile || "$phase" == test ]]
echo "$SLURMD_NODENAME $phase"
g++ --version | head -1
sha256sum "$blas"
cp "$src/LOCK.sha256" "$out/lock"
opts=(-std=c++17 -O3 -Wall -Wextra -ffp-contract=off)
core=core/backend
build(){
    local unit=$1 source=$2
    shift 2
    g++ "${opts[@]}" "$@" -I"$core" -c "$source" -o "$out/$unit.o"
}
finish(){
    local pid
    for pid in "$@"; do wait "$pid"; done
}
build layer "$core/quadrature.cpp" & a=$!
build spin "$core/spin.cpp" & b=$!
build io "$core/io.cpp" & c=$!
build ref-bench "$src/bench.cpp" & d=$!
finish "$a" "$b" "$c" "$d"
build ref-green "$core/greens.cpp" & a=$!
build ref-path "$core/transport.cpp" & b=$!
finish "$a" "$b"
link(){
    g++ "$out"/{layer,spin,io}.o "$out/$1-bench.o" "$out/$1-green.o" "$out/$2-path.o" \
        -o "$out/$2" -lcrypto -lquadmath -ldl
    sha256sum "$out/$2"
}
link ref ref
if [[ "$phase" == test ]]; then
    build fast-bench "$src/bench.cpp" -I"$src/backend" & a=$!
    build fast-green "$src/backend/greens.cpp" & b=$!
    build fast-path "$src/backend/transport.cpp" & c=$!
    build shadow-path "$src/backend/transport.cpp" -DDQCP_R_SCREEN=2 & d=$!
    finish "$a" "$b" "$c" "$d"
    link fast fast
    link fast shadow
fi
srun -n1 -c1 --cpu-bind=cores "$py" -B "$src/verify.py" "$phase" "$blas"
sha256sum -c --quiet "$src/LOCK.sha256"
(cd "$out" && sha256sum *.json sealed/*/* lock > seal && sha256sum --check --quiet seal)
echo COMPLETE
