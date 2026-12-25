#!/bin/bash
#SBATCH --constraint=epyc9755
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --cpus-per-task=16
#SBATCH --mem=144G
#SBATCH --output=space-%j.out
set -euo pipefail
umask 077
ulimit -c 0
export PATH=/work/example/dqcp_dmrg/venv_block2/bin:$PATH
export PYTHONPATH=$PWD PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE
sha256sum --quiet -c inputs.sha256
if [[ $1 == report ]]; then
    exec python -Bu tests/spaces_n10_report.py
fi
if [[ $1 == test ]]; then
    exec python -Bu tests/test_spaces.py "$2"
fi
if [[ $1 == spin ]]; then
    exec python -Bu tests/spin5_n10.py "$2"
fi
if [[ $1 == singlet ]]; then
    exec python -Bu tests/spin5_singlet.py "$2"
fi
exec python -Bu tests/spaces_n10.py "$1" "$2"
