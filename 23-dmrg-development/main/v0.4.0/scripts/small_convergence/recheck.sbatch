#!/bin/bash
#SBATCH -p normal
#SBATCH -C xeon8474c
#SBATCH --hint=nomultithread
#SBATCH -N1
#SBATCH -n1
#SBATCH -c2
#SBATCH --mem=4G
#SBATCH --array=0-5
#SBATCH --output=logs/fock-%A-%a.out
#SBATCH --time=01:00:00
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE OMP_DYNAMIC=FALSE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
sha256sum -c --quiet inputs.sha256
sha256sum -c --quiet recheck.sha256
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
python -Bu corrected.py 6 "$SLURM_ARRAY_TASK_ID" verify
date -Iseconds
echo "CHECKED 6 $SLURM_ARRAY_TASK_ID"
