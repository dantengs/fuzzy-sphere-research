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
case "$2" in vmc|walk|af04|af02|ed) ;; *) exit 2 ;; esac
folder="scratch/so3_blind/$2"
test -d "$folder"
test ! -e "$folder/STARTED"
test ! -e "$folder/QUARANTINED"
trap 'if [[ ! -e "$folder/receipt.json" ]]; then touch "$folder/QUARANTINED"; fi' EXIT
/usr/bin/python3 -I -B -S experiments/so3_mc/scale/run.py run "$1" "$2" "$3"
test -s "$folder/VERIFIED"
