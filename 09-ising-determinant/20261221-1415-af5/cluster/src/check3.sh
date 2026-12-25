#!/bin/bash
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
R=/nfs/work/researcher/ising_native_20261221
P=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python
echo "$SLURMD_NODENAME"; lscpu |grep -E 'Thread|Model name'
"$P" -I -B -c 'import numpy,scipy;print(numpy.__version__,scipy.__version__)'
which g++ || :
ls /usr/lib64/libgomp* || :
source "$R/staging/use_cc_v3.sh"
cd "$T"
g++ --version|head -1
find "$T" -iname '*gomp*' -o -name omp.h
echo '#include <omp.h>
int main(){return omp_get_max_threads()!=1;}' >test.cc
g++ -std=c++17 -O3 -march=native -fopenmp -c test.cc -o test.o
g++ test.o /usr/lib64/libpthread.so.0 /usr/lib64/libgomp.so.1 -o test
./test
