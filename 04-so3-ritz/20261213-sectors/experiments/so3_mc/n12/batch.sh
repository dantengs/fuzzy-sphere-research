#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --no-requeue
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
set -euo pipefail
umask 077
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
[[ "$2" =~ ^[a-z][a-z0-9_]{0,30}$ ]]
f="scratch/so3_blind/$2"
test -d "$f"
test ! -e "$f/STARTED"
test ! -e "$f/QUARANTINED"
success=no
trap 'if [[ "$success" != yes ]] || [[ ! -s "$f/VERIFIED" ]]; then touch "$f/QUARANTINED"; fi' EXIT
/usr/bin/python3 -I -B -S experiments/so3_mc/n12/engine.py run "$1" "$2" "$3"
test -s "$f/VERIFIED"
success=yes
