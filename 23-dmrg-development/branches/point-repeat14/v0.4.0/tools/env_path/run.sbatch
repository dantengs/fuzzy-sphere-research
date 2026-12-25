#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --output=logs/path-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
job="$SLURM_JOB_ID"
scontrol show job -o "$job" > "logs/$job.start"
if [[ -f v0.4.0/tools/pair_transfer/repeat_point.py ]]; then
    test "$SLURM_JOB_NODELIST" = example-node-384-4
else
    test "$SLURM_JOB_NODELIST" = example-node-384-0
fi
mkdir tmp
export TMPDIR="$PWD/tmp" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
source /work/example/dqcp_dmrg/venv_block2/bin/activate
unset PYTHONPATH
sha256sum -c --quiet staged.sha256
get() { python -B -c 'import json,sys; print(json.load(open("revision.json"))[sys.argv[1]])' "$1"; }
build=$(get build)
cache=$(get cache)
v=v0.4.0
tool=$v/tools/env_path
test "$(uname -m)" = x86_64
lscpu |grep -E '^(Architecture|Model name|Flags):' >logs/cpu
grep -Eq '^Architecture: +x86_64' "$build/logs/cpu"
sha256sum -c "$build/logs/libpython.sha256"
cmp "$tool/walk.cpp" "$build/$tool/walk.cpp"
test ! -e walk.so
cp "$build/walk.so" walk.so
echo "$(get library)  walk.so" |sha256sum -c -
ldd -r walk.so |tee logs/links
if grep -Eq 'not found|undefined symbol' logs/links;then exit 1;fi
cmp qa/n6/cache.sha256 "$cache/cache.sha256"
( cd "$cache";sha256sum --quiet -c cache.sha256 )
for f in v0.3.0/tests/_native_gemm.so v0.4.0/tools/env_batch/project.so;do
    test ! -e "$f"
    cp "$cache/$f" "$f"
done
sha256sum -c qa/n6/cache.sha256
python -B "$tool/bridge.py"
( cd candidate;sha256sum --quiet -c bundle.sha256 )
sha256sum walk.so v0.3.0/tests/_native_gemm.so v0.4.0/tools/env_batch/project.so > native.sha256
find candidate -type f | LC_ALL=C sort |xargs sha256sum > candidate.sha256
cat staged.sha256 native.sha256 candidate.sha256 > inputs.sha256
sha256sum -c --quiet inputs.sha256
python -B - <<'PY'
import sys,importlib.metadata as metadata
assert sys.version_info[:2]==(3,9)
print("ENVIRONMENT",sys.version)
for name in ("numpy","scipy","block2"):
    print(name,metadata.version(name))
PY
v="$PWD/$v"
s="$v/scripts"
export PYTHONPATH="$v:$v/tools:$PWD/v0.3.0:$PWD/v0.3.0/tests:$s/coupling_n6:$s/calibration_speed:$PWD/qa/n6"
entry=$tool/trial.py
transfer=$(python -B -c 'import json; print(json.load(open("revision.json")).get("transfer",False))')
if [[ "$transfer" == True ]];then
    export PYTHONPATH="$PYTHONPATH:$PWD/$tool:$s/cal14:$s/fastg:$s/physics_jt:$s/calibration"
    entry=$v/tools/pair_transfer/transfer.py
    if [[ -f "$v/tools/pair_transfer/repeat_point.py" ]];then
        test "$(get repeat)" = True
        python -B "$v/tools/pair_transfer/repeat_point.py" --prepare
    else
        python -B "$v/tools/pair_transfer/anchor.py"
    fi
    cat parent.sha256 >>inputs.sha256
    sha256sum --strict -c --quiet inputs.sha256
fi
python -Bu "$s/cal14/pin.py" "$entry"
sha256sum --strict -c --quiet inputs.sha256
echo "FINISHED $job"
