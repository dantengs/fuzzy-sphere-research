#!/bin/bash
#SBATCH --partition=normal
#SBATCH --cpus-per-task=1
#SBATCH --time=00:12:00
#SBATCH --mem=3G
#SBATCH --array=0-11
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export BLAS=/scratch/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so
cd src
sha256sum -c ../smoke.sha256 --quiet
/scratch/researcher/venv_dqcp_v2/bin/python -B - <<'PY'
import os, json
from frontend.run import launch
from frontend.config import validate
k = int(os.environ['SLURM_ARRAY_TASK_ID'])
n = 8 if k<6 else 12
cfg=json.load(open('configs/blind_n12.json'))
L = 268 if n==8 else 344
steps = range(1,11) if n==8 else range(1,19)
cfg.update(slices=L, n=n, relatives=list(range(0,n,2)), chain_id=k%6,
           task_id=f'var-check-20261212-n{n}', warmup=80, block_length=2,
           checkpoint_every=40, trace=1, pairs=[[L//2-a,L//2+a] for a in steps])
launch(validate(cfg),f'../pilot/n{n}/chain-{k%6}', '../bin/dqcp_cpu',os.environ['BLAS'])
PY
echo complete
