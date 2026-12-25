#!/bin/bash
#SBATCH -p normal
#SBATCH -N1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$PWD/../parent/a11/v0.3.0"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
sha256sum --quiet -c inputs.sha256
(cd ../parent;sha256sum --quiet -c inputs.sha256)
out="result-$SLURM_JOB_ID"
mkdir "$out"
for name in lift cost audit slope;do
  python -Bu ../parent/timed.py "$name" "scripts/calibration_speed/$name.py" results_cluster "$out"
done
python -Bu ../parent/timed.py tests tests/test_calibration_speed.py
sha256sum --quiet -c inputs.sha256
sha256sum "$out"/*.csv >"$out/derived.sha256"
