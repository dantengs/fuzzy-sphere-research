#!/bin/bash
#SBATCH -p normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
phase=$1
role=$2
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD:$PWD/scripts/cal14:$PWD/scripts/fastg:$PWD/scripts/physics_jt:$PWD/scripts/calibration:$PWD/scripts/coupling_n6:$PWD/a11/v0.3.0:$PWD/a11/v0.3.0/tests:$PWD/batch"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
hostname
date -Iseconds
test "$role" == pair
sha256sum --quiet -c inputs.sha256
sha256sum --quiet -c "$phase/locked.sha256"
sha256sum --quiet -c readout.sha256
sha256sum --quiet -c pilot.sha256
sha256sum --quiet -c speed.sha256
if [[ -e pilot2.sha256 ]];then
    sha256sum --quiet -c pilot2.sha256
    sha256sum --quiet -c edge6.sha256
    export PYTHONPATH="$PWD/readout:$PYTHONPATH"
    solver=readout/solve14.py
else
    sha256sum --quiet -c fit.sha256
    export PYTHONPATH="$PWD/scripts/cal12:$PWD/scripts/calibration_speed:$PYTHONPATH"
    solver=scripts/cal14/solve14.py
fi
if [[ "$phase" != env6 ]];then sha256sum --quiet -c env6.sha256; fi
export DQCP_ENV_MANIFEST_SHA256=e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac
ext="$PWD/speed/extension"
( cd "$ext"; echo "$DQCP_ENV_MANIFEST_SHA256  bundle.sha256" |sha256sum -c -;sha256sum --quiet -c bundle.sha256 )
cache=$(python -B - "$phase/plan.json" <<'PY'
import json,os,sys
from pathlib import Path
from hashlib import sha256
plan=json.loads(Path(sys.argv[1]).read_text())
if plan.get("extension")!=os.environ["DQCP_ENV_MANIFEST_SHA256"] or plan.get("cache_mib") not in (32,96):
    raise ValueError("different extension")
if plan.get("round_limit") or plan["readout"]!="boundary" or plan["name"]!=Path(sys.argv[1]).parent.name:
    raise ValueError("incorrect schedule")
if sha256(Path(plan["proof"]).read_bytes()).hexdigest()!=plan["proof_sha"]:
    raise ValueError("changed upstream measurement")
print(plan["cache_mib"])
PY
)
export DQCP_ENV_MIB="$cache"
python -Bu scripts/calibration/timed.py solve "$ext/worker.py" "$solver" "$phase" pair
date -Iseconds
