#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:20:00
set -euo pipefail
export PYTHONPATH=/nfs/work/researcher/dqcp_thermal3200_20261212.on2_qi48/release/src
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/nfs/work/researcher/venv_dqcp_v2/bin/python
analyzer=/nfs/work/researcher/dqcp_production_20261212.oCWNFh/analysis_check_20261212/analyze_checkpoints.py
old=/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/pilot_first
new=/nfs/work/researcher/dqcp_thermal3200_20261212.on2_qi48/production
out=/nfs/work/researcher/dqcp_thermal3200_20261212.on2_qi48/analysis/g1p0.json
oldpin=e1aba0c74d6d912b9c1ba42890c948b1e1486fee0bb68c83ef057889c0d76c7f
newpin=2c03634253a710a407c53550d064c68793f8e097676e5379ca06d4ec359d99c4
echo '67fed88e70e71f85bf788e4cb6d1b36257bbae4cac3947e17c25c786e5aa3dc8  '"$analyzer" | sha256sum -c --quiet
"$py" -B "$analyzer" \
  --group h1600="$old/pilot_N8_g1p0_theta13p76_gaussian" \
  --group c1600="$old/pilot_N8_g1p0_theta13p76_zeros" \
  --group h3200="$new/thermal3200_N8_g1p0_theta13p76_gaussian" \
  --group c3200="$new/thermal3200_N8_g1p0_theta13p76_zeros" \
  --pin h1600="$oldpin" --pin c1600="$oldpin" \
  --pin h3200="$newpin" --pin c3200="$newpin" \
  --window 0.48:0.80 --window 0.60:1.00 --output "$out"
