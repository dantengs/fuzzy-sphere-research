#!/bin/bash
#SBATCH --constraint=epyc9755
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=native-%j.out
set -euo pipefail
ulimit -c 0
umask 077
v=/work/example/dqcp_dmrg/venv_block2
if [[ $1 == build ]]; then
    p=$v/lib/python3.9/site-packages/block2.libs
    test ! -e tests/_native_gemm.so
    g++ -O3 -std=c++17 -fPIC -fopenmp -I"$v/include" -c tests/native_gemm.cpp -o native_gemm.o
    g++ -shared -Wl,-z,defs -Wl,-rpath,"$v/lib:$p" -Wl,--no-as-needed native_gemm.o "$p"/libgomp-*.so* "$v/lib"/libmkl_{intel_lp64,core,gnu_thread}.so.2 -o tests/_native_gemm.so
    exit 0
fi
export PATH=$v/bin:$PATH PYTHONPATH=$PWD PYTHONNOUSERSITE=1
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_DYNAMIC=FALSE
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
sha256sum --quiet -c inputs.sha256
sha256sum tests/_native_gemm.so
if [[ $1 == audit ]]; then exec python -Bu tests/native_audit.py "$2"; fi
if [[ $1 == debug ]]; then exec python -Bu tests/native_debug.py; fi
if [[ $2 == cross || $2 == reverse ]]; then
    case "$1" in
        pair) parts=(G tasked K Gtasked) ;;
        pair_resume) parts=(Gtasked K tasked G) ;;
        *) exit 2 ;;
    esac
    if [[ $2 == reverse ]]; then
        parts=("${parts[3]}" "${parts[2]}" "${parts[1]}" "${parts[0]}")
    fi
    for mode in "${parts[@]}"; do
        echo "$1 $mode"
        python -Bu tests/native_action.py "$1" "$mode"
    done
    exec python -Bu tests/native_audit.py "$1"
fi
exec python -Bu tests/native_action.py "$1" "$2"
