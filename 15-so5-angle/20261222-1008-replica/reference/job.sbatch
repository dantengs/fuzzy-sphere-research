#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --job-name=n5-ref
#SBATCH --no-requeue
#SBATCH --output=%j.out
#SBATCH --error=%j.err
set -euo pipefail
umask 077
root=/nfs/work/researcher/so5_n5_angle_20261222/reference
src="$root/v2"
mode=$1
lock=$2
[[ "$SLURMD_NODENAME" == epyc9755-* && "$SLURM_SUBMIT_DIR" == "$root" ]]
out="$root/job-$SLURM_JOB_ID"
mkdir "$out" "$out/sealed"
cd "$out"
check_lock() {
    ( cd "$src"
      echo "$lock  LOCK.sha256" | sha256sum --quiet -c -
      sha256sum --quiet -c LOCK.sha256 )
}
check_lock
cp "$src/LOCK.sha256" lock
if [[ "$mode" == preflight ]]; then
    [[ "$SLURM_CPUS_PER_TASK" == 1 && "$#" == 2 ]]
elif [[ "$mode" == compute ]]; then
    [[ "$SLURM_CPUS_PER_TASK" == 12 && "$3" =~ ^[0-9]+$ && "$#" == 4 ]]
    preflight="$root/job-$3"
    ( cd "$preflight"
      echo "$4  seal" | sha256sum --quiet -c -
      sha256sum --quiet -c seal
      test -f COMPLETE
      grep -Fq '"mode": "preflight", "passed": true' status.json )
    cmp lock "$preflight/lock"
    echo "$4  job-$3/seal" > dependency
else
    exit 2
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME OPENBLAS_CORETYPE
py=/nfs/work/researcher/venv_dqcp_v2/bin/python
echo "1143733d3cbc738039e938d5875bb694641cf898f4f39f22c956e5b4d974c278  $py" > interpreter
sha256sum --quiet -c interpreter
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=cores \
     "$py" -I -B "$src/inputs/p03run/cluster/timed.py" runtime.txt \
     "$py" -I -B "$src/mirror.py" "$mode" >sealed/run.log 2>&1
check_lock
sha256sum --quiet -c interpreter
if [[ "$mode" == preflight ]]; then
    files=(sealed/discrete200.npz)
else
    files=(sealed/discrete200.npz sealed/continuous200.npz sealed/continuous300.npz sealed/ground.npz dependency)
fi
sha256sum lock status.json interpreter runtime.txt sealed/checks.json sealed/run.log "${files[@]}" > seal
sha256sum --quiet -c seal
chmod a-w lock status.json interpreter runtime.txt sealed/* sealed seal "${files[@]}"
touch COMPLETE
chmod a-w COMPLETE .
echo "COMPLETE $mode"
