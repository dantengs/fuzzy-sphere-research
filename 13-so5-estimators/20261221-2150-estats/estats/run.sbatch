#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=1024M
#SBATCH --time=00:08:00
#SBATCH --job-name=E-audit
#SBATCH --output=estats/%j.log
#SBATCH --error=estats/%j.err
set -euo pipefail
umask 077
cd /nfs/work/researcher/so5_n5_match_20261221
src=estats/v1
test "$SLURMD_NODENAME" = epyc7j13-256-0
test "$SLURM_CPUS_PER_TASK" = 1
echo "$2  $src/LOCK.sha256" | sha256sum --check --quiet
sha256sum --check --quiet "$src/LOCK.sha256"
source p03/cluster/env.sh
case "$1" in
  synthetic)
    srun --cpu-bind=cores "$py" -B "$src/test_synthetic.py"
    (set -C; echo "$2" > "estats/synthetic-$SLURM_JOB_ID.ok")
    ;;
  mc01|fresh01)
    [[ "$3" =~ ^[0-9]+$ ]]
    test "$(cat "estats/synthetic-$3.ok")" = "$2"
    [[ "$1" = mc01 || "$4" = fresh01-authorized ]]
    srun --cpu-bind=cores "$py" -B "$src/audit.py" "$1"
    ;;
  *) exit 64 ;;
esac
sha256sum --check --quiet "$src/LOCK.sha256"
echo COMPLETE
