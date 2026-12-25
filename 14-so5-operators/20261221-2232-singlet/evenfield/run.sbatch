#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:07:00
#SBATCH --job-name=evenfield
#SBATCH --no-requeue
#SBATCH --output=evenfield/%j.log
#SBATCH --error=evenfield/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=evenfield/$1
out=evenfield/job-$SLURM_JOB_ID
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
    fast=pqham/v04
    combined="$fast/build/combined-src.Q4jMko"
    (cd "$fast" && sha256sum --quiet -c build_inputs.sha256)
    (cd "$combined" && sha256sum --quiet -c source.sha256)
    # Compile once per backend, link the very same objects twice. First
    # reproduce its locked executable. Replace only main for verification.
    build(){
        local name=$1 dir=$2 layer=$3 exe=$4
        shift 4
        local obj="$out/$name-objects"
        mkdir "$obj"
        local opts=(-std=c++17 -O3 -Wall -Wextra -ffp-contract=off -march=znver3 "$@" -I"$dir")
        local unit
        for unit in greens io main observables sampler spin transport; do
            g++ "${opts[@]}" -c "$dir/$unit.cpp" -o "$obj/$unit.o"
        done
        g++ "${opts[@]}" -c "$layer" -o "$obj/layer.o"
        g++ "${opts[@]}" -c "$src/fixed_main.cpp" -o "$obj/fixed.o"
        local tail=("$obj"/{observables,layer,sampler,spin,transport}.o -lcrypto -lquadmath -ldl)
        g++ "${opts[@]}" "$obj"/{greens,io,main}.o "${tail[@]}" -o "$obj/rebuilt"
        cmp "$obj/rebuilt" "$exe"
        sha256sum "$obj/rebuilt" "$exe"
        g++ "${opts[@]}" "$obj"/{greens,io,fixed}.o "${tail[@]}" -o "$out/$name"
    }
    build original core/backend core/backend/quadrature.cpp solver
    build combined "$combined/backend" "$fast/layer.cpp" "$fast/build/combined" -DDQCP_OVERLAP_SCREEN=1
    (cd "$out" && sha256sum original combined > binaries && sha256sum -c --quiet binaries)
else
    [[ "$SLURMD_NODENAME" =~ ^example-node-384-[0-4]$ && "$3" =~ ^[0-9]+$ ]]
    [[ "$4" =~ ^[578]$ && "$5" =~ ^(zeros|gaussian)$ ]]
    bin=evenfield/job-$3
    cmp "$out/lock" "$bin/lock"
    (cd "$bin" && sha256sum -c --quiet binaries)
    if [[ "$4" == 5 ]]; then
        export PYTHONPATH="$root/core:$root/p03:$root/p07/audit"
    fi
    srun -n1 -c1 --cpu-bind=cores "$py" -B "$src/audit.py" "$4" "$5" "$bin" "$blas"
    (cd "$out" && sha256sum checks.json sealed/* lock > seal && sha256sum --check --quiet seal)
fi
sha256sum -c --quiet "$src/LOCK.sha256"
echo COMPLETE
