set -euo pipefail
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH
py=/nfs/work/researcher/venv_dqcp_v2/bin/python
blas=/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so
test -x "$py"
test -f "$blas"
root=$PWD
