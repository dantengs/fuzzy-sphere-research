#!/bin/bash
#SBATCH --job-name=ising-ground5-r2-compare
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/nfs/work/researcher/ising_ground_n5_20261220_r2/comparison-logs/%j.out
#SBATCH --error=/nfs/work/researcher/ising_ground_n5_20261220_r2/comparison-logs/%j.err
set -eu
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 GOTO_NUM_THREADS=1
RUN=/nfs/work/researcher/ising_ground_n5_20261220_r2
cd -- "$RUN/mc/source"
printf '4d21d76245d1323351faf2a58b919be76dfb17eadf095690dbb9a4bba0fa8839  ground_compare.py\n' | sha256sum -c -
test ! -e "$RUN/comparison"
exec /nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python -B -E -s "$RUN/mc/source/ground_compare.py" "$RUN/mc/results" "$RUN/ed/results" "$RUN/comparison"
