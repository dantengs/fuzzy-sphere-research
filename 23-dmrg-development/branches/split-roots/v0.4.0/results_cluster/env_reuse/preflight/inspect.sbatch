#!/bin/bash
#SBATCH -p normal
#SBATCH --hint=nomultithread
#SBATCH -N1
#SBATCH -n1
#SBATCH -c1
#SBATCH -w epyc7j13-256-0
#SBATCH --mem=1G
#SBATCH --output=inspect-%j.out
set -euo pipefail
ulimit -c 0
source /work/example/dqcp_dmrg/venv_block2/bin/activate
hostname;date -Is
g++ --version; lscpu|head -22
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONNOUSERSITE=1
python -B - <<'PY'
import sys,importlib.metadata as m, sysconfig, pathlib, numpy
print(sys.version)
print(sysconfig.get_path("include"),pathlib.Path(sysconfig.get_path("include"),"Python.h").exists(),numpy.get_include())
for p in ["numpy","scipy","block2","Cython","pybind11","cffi","numba"]:
 try: print(p,m.version(p))
 except m.PackageNotFoundError:print("no",p)
PY
date -Is
