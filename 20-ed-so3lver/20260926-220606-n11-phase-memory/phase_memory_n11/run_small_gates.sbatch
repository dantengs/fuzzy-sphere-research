#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --job-name=ZhouPhaseGate
#SBATCH --output=/nfs/work/researcher/phase_memory_n11_20260926/gate-%j.out
#SBATCH --error=/nfs/work/researcher/phase_memory_n11_20260926/gate-%j.err
set -euo pipefail
: "${PHASE_STAGE_ROOT:?}"
: "${PHASE_TILED_PACKAGE:?}"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
bash "$PHASE_STAGE_ROOT/run_small_gates.sh"
echo "UTC_END=$(date -u +%FT%TZ)"
