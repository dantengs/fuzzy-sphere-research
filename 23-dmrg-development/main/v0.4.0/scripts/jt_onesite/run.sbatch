#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --nodelist=example-node-384-2
#SBATCH --cpus-per-task=16
#SBATCH --output=logs/jtone-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
job="$SLURM_JOB_ID"
scontrol show job -o "$job" >"logs/$job.start"
test "$SLURM_JOB_NODELIST" = example-node-384-2
test "$SLURM_CPUS_PER_TASK" -eq 16
test "$SLURM_MEM_PER_NODE" -le 65536
n="$1"
[[ "$n" =~ ^(6|8|10)$ ]]
root=/work/example/dqcp_dmrg
source "$root/venv_block2/bin/activate"
unset PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=16 OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
mkdir runs tmp
export TMPDIR="$PWD/tmp"
base="$PWD/v0.4.0/scripts"
here="$base/jt_onesite"
cache="$root/main-qa-1223/native-cache/$(sha256sum qa/n6/cache.sha256 | cut -d' ' -f1)"
join="$root/v0.4.0/spin5-t-1223/parent/batch/verify_native/join.so"
cat revision.json
sha256sum --quiet -c staged.sha256
sequence=$(python -B - "$here" "$n" <<'PY'
import json,sys
sys.path.insert(0,sys.argv[1])
from policy import order
with open("revision.json") as fp:
    rev=json.load(fp)
group=rev.get("group","onesite")
print(group,*order(int(sys.argv[2]),"s1" if group=="scalar" else group))
PY
)
read -ra fields <<< "$sequence"
group="${fields[0]}"
order=("${fields[@]:1}")
entry=step.py
phases=(first strict check)
if [[ "$group" == scalar ]];then
    entry=scalar.py
    phases=(mean)
fi
python -B "$base/spin5_t/stage.py" --out snapshot
(
    cd snapshot
    sha256sum --quiet -c source.sha256
    cmp ../qa/n6/cache.sha256 "$cache/cache.sha256"
    (cd "$cache"; sha256sum --quiet -c cache.sha256)
    for f in v0.3.0/tests/native_gemm.{cpp,py} v0.4.0/tools/env_batch/{benchmark.py,project.cpp};do
        cmp "$f" "$cache/$f"
    done
    for f in v0.3.0/tests/_native_gemm.so v0.4.0/tools/env_batch/project.so;do
        cp "$cache/$f" "$f"
    done
    cp "$join" v0.4.0/tools/verify_native/join.so
    cat ../qa/n6/cache.sha256 >native.sha256
    echo '8a18ba557227c33f2a013e1c26f148e9d7d8c272d4492dfe5f8d8f2f3c453fb8  v0.4.0/tools/verify_native/join.so' >>native.sha256
    sha256sum --quiet -c native.sha256
)
cat staged.sha256 >inputs.sha256
sed 's|  |  snapshot/|' snapshot/{source,native}.sha256 >>inputs.sha256
sha256sum --quiet -c inputs.sha256
v="$PWD/snapshot/v0.4.0"
for method in "${order[@]}";do
    for phase in "${phases[@]}";do
        python -Bu "$v/scripts/calibration/timed.py" "$method-$phase" "$v/scripts/cal14/pin.py" \
            "$here/$entry" "$n" "$method" "$phase"
        test -s "runs/$method/$phase-imports.json"
        sha256sum --quiet -c inputs.sha256
    done
done
echo "FINISHED $job"
