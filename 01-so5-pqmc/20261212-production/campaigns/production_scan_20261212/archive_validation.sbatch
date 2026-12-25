#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --nodelist=epyc7j13-256-1
set -euo pipefail
base=/nfs/work/researcher/dqcp_pilot_20261212.vARv0M
tool=$base/archive_tools/prepare_verified_archive_v3.py
printf '%s  %s\n' c187d62a666256fd2e0f98788be5c1fe91ec854489ea52174c9d14c39219fed1 "$tool" | sha256sum -c -
export PYTHONPATH="$base/release/src" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/nfs/work/researcher/venv_dqcp_v2/bin/python -B "$tool" \
  "$base/pilot_first/pilot_N8_g1p0_theta13p76_gaussian/chain-0" \
  "$base/archive_staging/validation/n8g1_theta13p76_chain0_v3" \
  --campaign-sha256 e1aba0c74d6d912b9c1ba42890c948b1e1486fee0bb68c83ef057889c0d76c7f \
  --release-sha256 6e2ca4e33f644d0d476720a49d4987447b3e289e306afd2cddd7fe875fdf2280
