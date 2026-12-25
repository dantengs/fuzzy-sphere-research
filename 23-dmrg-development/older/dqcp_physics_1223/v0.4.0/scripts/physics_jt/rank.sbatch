#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-1
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONPATH="$PWD/v0.3.0:$PWD/v0.3.0/tests" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
sha256sum --quiet -c inputs.sha256
sha256sum inputs.sha256
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
base=v0.4.0/scripts/physics_jt
python -B "$base/timed.py" rank.time.json "$base/rank.py"
date -Iseconds
echo "RANK_DONE"
