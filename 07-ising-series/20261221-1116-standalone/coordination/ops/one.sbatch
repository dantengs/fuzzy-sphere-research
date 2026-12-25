#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --open-mode=append
set -euo pipefail
umask 077
export LC_ALL=C.UTF-8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 GOTO_NUM_THREADS=1 JULIA_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME ISING_MC_BACKEND
export R=/nfs/work/researcher/ising_native_20261221
export P=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python
export INC="$R/py-devel/usr/include/python3.9"
export A="$R/attempts/$1"
test "$SLURM_CPUS_PER_TASK" = 1
case "$SLURMD_NODENAME" in epyc9755-*) ;; *) exit 83 ;; esac
cd "$R"
sha256sum --quiet --check "$A/inputs.sha256"
sha256sum --quiet --check snapshots/preflight.sha256
cd "$A"
test ! -e started
( set -C; printf '%s %s %s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME" "$(date -Is)" > started )
export CPU_ID=$("$P" -I -B -c 'import os; print(min(os.sched_getaffinity(0)))')
exec taskset -c "$CPU_ID" bash -eu -o pipefail ./action.sh
