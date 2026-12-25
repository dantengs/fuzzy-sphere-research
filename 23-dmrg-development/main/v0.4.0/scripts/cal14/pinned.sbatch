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
export PYTHONPATH="$PWD/pinned:$PWD/probe:$PWD/readout:$PWD/scripts/calibration_speed:$PWD:$PWD/scripts/cal14:$PWD/scripts/fastg:$PWD/scripts/physics_jt:$PWD/scripts/calibration:$PWD/scripts/coupling_n6:$PWD/a11/v0.3.0:$PWD/a11/v0.3.0/tests:$PWD/batch"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=threads OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
hostname
date -Iseconds
sha256sum -c --quiet inputs.sha256
sha256sum --quiet -c "$phase/locked.sha256"
sha256sum --quiet -c readout.sha256
sha256sum --quiet -c probe.sha256
sha256sum --quiet -c pilot.sha256
case "$role" in pair|current|stress) ;; *) exit 1 ;; esac
sha256sum --quiet -c probe6.sha256
sha256sum --quiet -c env6.sha256
sha256sum --quiet -c speed.sha256
sha256sum --quiet -c pinned.sha256
if [[ "$phase" != pin6* ]];then sha256sum --quiet -c pinned6.sha256; fi
grep -E '^MemTotal:|^MemAvailable:' /proc/meminfo
lscpu |grep -E '^Model name|^CPU\(s\)|^Socket\(s\)|^Thread\(s\)'
export DQCP_ENV_MANIFEST_SHA256=e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac
ext="$PWD/speed/extension"
cmd=(probe/solve14.py "$phase" "$role")
python -B - "$phase/plan.json" "$role" <<'PY'
import hashlib,json,os,sys
from pathlib import Path
p=json.loads(Path(sys.argv[1]).read_text())
if p["N"] not in (6,12,14) or not p["parent"] or not p.get("proof"):
    raise ValueError("missing identity")
generator = "pinned/advance.py"
if "svd_retry" in p:
    generator = "svdretry/advance.py"
    if ("extension" not in p or p["svd_retry"]!=hashlib.sha256(Path("svdretry/svd_retry.py").read_bytes()).hexdigest()
            or p["solver"]!=hashlib.sha256(Path("probe/solve14.py").read_bytes()).hexdigest()):
        raise ValueError("wrong SVD recovery policy")
if p["generator"]!=hashlib.sha256(Path(generator).read_bytes()).hexdigest():
    raise ValueError("wrong generator")
if p["proof_sha"]!=hashlib.sha256(Path(p["proof"]).read_bytes()).hexdigest():
    raise ValueError("changed upstream reference")
if ("extension" in p) and (sys.argv[2]!="pair" or p["cache_mib"]!=96 or
        p["extension"]!=os.environ["DQCP_ENV_MANIFEST_SHA256"] or p["readout"]!="boundary"):
    raise ValueError("wrong worker")
PY
if grep -q '"extension":' "$phase/plan.json";then
    ( cd "$ext";echo "$DQCP_ENV_MANIFEST_SHA256  bundle.sha256" |sha256sum -c -;sha256sum --quiet -c bundle.sha256 )
    if grep -q '"svd_retry":' "$phase/plan.json";then
        sha256sum --quiet -c svdretry.sha256
        if [[ "$phase" != svd6* ]];then sha256sum --quiet -c svdretry6.sha256; fi
        cmd=(svdretry/svd_retry.py "$phase" "$role")
    fi
    export DQCP_ENV_MIB=96
    cmd=("$ext/worker.py" "${cmd[@]}")
fi
python -Bu scripts/calibration/timed.py solve pinned/pin.py "${cmd[@]}"
date -Iseconds
