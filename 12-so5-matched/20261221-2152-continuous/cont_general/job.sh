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
  small) sizes="4 5"; test "$SLURM_CPUS_PER_TASK" = 4 ;;
  eight) sizes="8"; test "$SLURM_CPUS_PER_TASK" = 32 ;;
  *) exit 2 ;;
esac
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
  echo "$1 $2"
} > runtime.txt
g++ -std=c++17 -O3 -march=native -ffp-contract=off -fopenmp -Wall -Wextra "$src/continuous.cpp" -o continuous
sha256sum continuous >> runtime.txt
ldd continuous >> runtime.txt
for n in $sizes; do
  mkdir "N$n"
  cd "N$n"
  echo "N $n"
  /usr/bin/time -v -o cost.txt "$job/continuous" "$n" 2>progress.log
  "$py" -B "$src/check.py" "$n"
  sha256sum sealed.json errors.json > complete
  cd "$job"
done
date -u >> runtime.txt
sha256sum N*/complete > complete
