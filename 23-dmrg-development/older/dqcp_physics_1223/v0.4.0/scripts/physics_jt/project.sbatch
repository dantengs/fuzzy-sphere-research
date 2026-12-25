#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-1
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=5G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONPATH="$PWD/v0.3.0:$PWD/v0.4.0/scripts" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE OMP_DYNAMIC=FALSE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
sha256sum --quiet -c inputs.sha256
(cd ../sweeps01 && sha256sum --quiet -c receipts.sha256)
sha256sum inputs.sha256 ../sweeps01/receipts.sha256
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
base=v0.4.0/scripts/physics_jt
task="${1:-project}"
[[ $task == project || $task == center ]] || exit 1
for role in J T; do
    python -B "$base/timed.py" "$task-$role.time.json" "$base/$task.py" ../sweeps01 "$role"
done
date -Iseconds
echo "$task DONE"
