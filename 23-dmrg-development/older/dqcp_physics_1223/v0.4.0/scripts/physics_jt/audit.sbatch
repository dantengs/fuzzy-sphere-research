#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-1
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
sha256sum --quiet -c inputs.sha256
sha256sum inputs.sha256
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
base=v0.4.0/scripts/physics_jt
python -B "$base/timed.py" "audit-$SLURM_JOB_ID.time.json" "$base/report.py" .. \
   v0.4.0/results_cluster/small_convergence/reference.csv "audit-$SLURM_JOB_ID" "$@"
if [[ -e v0.4.0/results_cluster/coupling_n6/proposals.json ]]; then
    export PYTHONPATH="$PWD/v0.4.0/scripts"
    python -B "$base/timed.py" "scan-$SLURM_JOB_ID.time.json" "$base/scan.py" "audit-$SLURM_JOB_ID"
fi
date -Iseconds
echo "AUDIT_DONE"
