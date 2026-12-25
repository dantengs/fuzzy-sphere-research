#!/bin/bash
#SBATCH --constraint=epyc9755
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH -B 1:128:1
#SBATCH --distribution=block:block
#SBATCH --mem=18G
#SBATCH --output=check-%j.out
set -euo pipefail
umask 077
[[ $1 =~ ^(43856|43862)$ && $2 =~ ^(H|labels|aux|replay|sector2|sector3)$ ]]
sha256sum --quiet -c inputs.sha256
export PATH=/work/example/dqcp_dmrg/venv_block2/bin:$PATH
export PYTHONPATH="$PWD" PYTHONNOUSERSITE=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=32 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_MAX_ACTIVE_LEVELS=2
cpu=$(python -B tests/perf_numa.py node)
exec srun -n1 -c32 --cpu-bind=cores --mem-bind="map_mem:$cpu" \
    python -Bu tests/residual_n8.py "$1" "$2"
