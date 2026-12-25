#!/bin/bash
set -euo pipefail
umask 077
src=$SLURM_SUBMIT_DIR
cd "$src"
test "$(sha256sum manifest.sha256 | cut -d' ' -f1)" = "$1"
sha256sum -c --quiet manifest.sha256
source "$src/env.sh"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=spread OMP_DYNAMIC=false
case "$2" in
  5) test "$SLURM_CPUS_PER_TASK" = 4 ;;
  7)
    test "$SLURM_CPUS_PER_TASK" = 16
    test "$(sha256sum physics.json | cut -d' ' -f1)" = "$3"
    test "$(sha256sum "attempt-$4/complete" | cut -d' ' -f1)" = "$5"
    (cd "attempt-$4" && sha256sum -c --quiet complete)
    ;;
  *) exit 2 ;;
esac
n=$2
job=$src/attempt-$SLURM_JOB_ID
mkdir "$job"; cd "$job"
{
  date -u
  hostname
  scontrol show job "$SLURM_JOB_ID"
  grep Cpus_allowed_list /proc/self/status
  lscpu
  g++ --version
  "$py" -c "import numpy,scipy,sys;print(sys.version,numpy.__version__,scipy.__version__)"
  echo "$@"
} > runtime.txt
g++ -std=c++17 -O3 -march=native -ffp-contract=off -fopenmp -Wall -Wextra "$src/continuous.cpp" -o continuous
sha256sum continuous >> runtime.txt
ldd continuous >> runtime.txt
./continuous "$n" weights
"$py" -B "$src/check.py" "$n" weights
/usr/bin/time -v -o cost.txt ./continuous "$n" run 2>progress.log
"$py" -B "$src/check.py" "$n" run
date -u >> runtime.txt
sha256sum main/*.npz audit/*.npz weights.txt coefficients.json sealed.json errors.json > complete
