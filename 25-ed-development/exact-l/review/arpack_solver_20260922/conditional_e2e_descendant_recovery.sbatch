#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=192G
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
#SBATCH --job-name=b033-recovery-e2e
#SBATCH --dependency=afterok:2733:2720:2736
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/conditional-e2e-%j.out
set -euo pipefail
TOOLS=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/coordinator_tools
export PYTHONPATH="$TOOLS/vendor${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python3 "$TOOLS/conditional_e2e_recovery.py" "$TOOLS/conditional_e2e_descendant_recovery_config.json" --submit
