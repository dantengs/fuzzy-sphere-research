#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --open-mode=append
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
date -Iseconds
hostname
df -h "$TMPDIR"
sha256sum -c --quiet inputs.sha256
sha256sum inputs.sha256
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
python -B -c 'import importlib.metadata as m, sys; print(sys.version, [(p,m.version(p)) for p in ["block2","numpy","scipy"]])'
if [[ "${3:-solve}" != verify ]]; then
    python -Bu run.py "$1" "$2" "${3:-solve}"
fi
python -Bu run.py "$1" "$2" verify
date -Iseconds
echo "JT_VERIFIED $1 $2"
