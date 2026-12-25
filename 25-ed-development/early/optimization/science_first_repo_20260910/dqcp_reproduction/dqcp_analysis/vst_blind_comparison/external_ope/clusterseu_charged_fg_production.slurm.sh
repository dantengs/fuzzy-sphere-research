#!/usr/bin/env bash
# Run one of the exact six non-pilot charged tasks after campaign admission.
# N6--N8 use the 4-CPU default. Submit N9-V with --cpus-per-task=8.
# Memory and time must be set from the corresponding N6-F/N9-F pilot receipt.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --exclude=example-node-384-4
#SBATCH --open-mode=append
#SBATCH --no-requeue
set -euo pipefail
: "${DQCP_CAMPAIGN_ADMISSION_ROOT:?validated campaign admission required}"
: "${DQCP_CONTROL_ROOT:?}" "${DQCP_TASK_MANIFEST:?}" "${DQCP_OUTPUT_ROOT:?}" "${SLURM_JOB_ID:?}" "${SLURM_CPUS_PER_TASK:?}" "${SLURM_MEM_PER_NODE:?}"
allocated_time_seconds="$(python3 -B "$DQCP_CONTROL_ROOT/collect_charged_pilot_scheduler_receipt.py" duration --job-id "$SLURM_JOB_ID")"
test "$allocated_time_seconds" -gt 0
python3 -B "$DQCP_CONTROL_ROOT/validate_charged_campaign_task.py" \
  --admission-root "$DQCP_CAMPAIGN_ADMISSION_ROOT" --manifest "$DQCP_TASK_MANIFEST" \
  --result-root "$DQCP_OUTPUT_ROOT" --threads "$SLURM_CPUS_PER_TASK" \
  --allocated-mem-bytes "$((SLURM_MEM_PER_NODE*1024*1024))" --allocated-time-seconds "$allocated_time_seconds"
exec bash "$DQCP_CONTROL_ROOT/clusterseu_charged_fg_pilot.slurm.sh"
