#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --output=logs/n6-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
job="$SLURM_JOB_ID"
scontrol show job -o "$job" > "logs/$job.start"
[[ "$SLURM_JOB_NODELIST" =~ ^example-node-384-[0-4]$ ]]
test "$SLURM_CPUS_PER_TASK" = 4
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
source /work/example/dqcp_dmrg/venv_block2/bin/activate
unset PYTHONPATH
export OMP_NUM_THREADS=4 OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
mkdir tmp
export TMPDIR="$PWD/tmp"
date -Is
cat revision.json
sha256sum -c --quiet staged.sha256
python -B - <<'PY'
import json,os,sys,importlib.metadata as meta
if os.environ["SLURM_JOB_NODELIST"]!=json.load(open("revision.json"))["node"]:
    raise RuntimeError("unexpected N6 allocation")
print("ENVIRONMENT",sys.version,sys.executable)
for name in ("block2","numpy","scipy","psutil","tomli"):
    print(name,meta.version(name))
PY
v="$PWD/v0.4.0"
s="$v/scripts"
cache=$(python -B -c 'import json; print(json.load(open("revision.json")).get("native_cache") or "")')
if [[ -z "$cache" ]] && ! command -v g++ >/dev/null;then
    cache=$(python -B -c 'import json; print(json.load(open("revision.json"))["cache_fallback"])')
fi
if [[ -z "$cache" ]];then
    ( cd v0.3.0 && bash tests/native_action.sbatch build )
    python -B "$v/tools/env_batch/build.py"
else
    echo "NATIVE_CACHE $cache"
    cmp qa/n6/cache.sha256 "$cache/cache.sha256"
    ( cd "$cache" && sha256sum --quiet -c cache.sha256 )
    for f in v0.3.0/tests/native_gemm.{cpp,py} v0.4.0/tools/env_batch/{benchmark.py,project.cpp}; do
        cmp "$f" "$cache/$f"
    done
    for f in v0.3.0/tests/_native_gemm.so v0.4.0/tools/env_batch/project.so;do
        test ! -e "$f"
        cp "$cache/$f" "$f"
    done
    sha256sum -c qa/n6/cache.sha256
fi
sha256sum v0.3.0/tests/_native_gemm.so v0.4.0/tools/env_batch/project.so > native.sha256
sha256sum -c --quiet staged.sha256
sha256sum v0.4.0/scripts/calibration_speed/boundary.py > readout.sha256
cat staged.sha256 native.sha256 readout.sha256 > inputs.sha256
export PYTHONPATH="$v:$v/tools:$PWD/v0.3.0:$PWD/v0.3.0/tests:$s/cal14:$s/fastg:$s/physics_jt:$s/calibration:$s/coupling_n6:$s/calibration_speed"
for phase in small warm;do
    for role in plan pair current stress combine;do
        sha256sum -c --quiet inputs.sha256
        python -Bu "$s/calibration/timed.py" "$phase-$role" "$s/cal14/pin.py" qa/n6/gate.py "$phase" "$role"
    done
done
sha256sum -c --quiet inputs.sha256
date -Is
echo "FINISHED $job"
