#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --nodelist=example-node-384-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --output=logs/t-smoke-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
job="$SLURM_JOB_ID"
scontrol show job -o "$job" >"logs/$job.start"
test "$SLURM_JOB_NODELIST" = example-node-384-0
test "$SLURM_CPUS_PER_TASK" -eq 8
source /work/example/dqcp_dmrg/venv_block2/bin/activate
unset PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=8 OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
mkdir tmp
export TMPDIR="$PWD/tmp"
here="$PWD/v0.4.0/scripts/spin5_t"
envdir="$PWD/snapshot"
root=/work/example/dqcp_dmrg
cache="$root/main-qa-1223/native-cache/$(sha256sum qa/n6/cache.sha256 |cut -d' ' -f1)"
join="${T_JOIN_SO:-$root/v0.4.0/spin5-t-1223/parent/batch/verify_native/join.so}"
cat revision
sha256sum --quiet -c staged.sha256
python -B "$here/stage.py" --out "$envdir"
(
    cd "$envdir"
    sha256sum --quiet -c source.sha256
    cmp ../qa/n6/cache.sha256 "$cache/cache.sha256"
    (cd "$cache";sha256sum --quiet -c cache.sha256)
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
v="$envdir/v0.4.0"
function run_t_phase() (
    phase="$1"
    shift
    mkdir "$phase"
    cd "$phase"
    mkdir logs "trial-$job"
    cat "$envdir"/{source,native}.sha256 >inputs.sha256
    (cd "$envdir";sha256sum --quiet -c "../$phase/inputs.sha256")
    python -Bu "$v/scripts/calibration/timed.py" "$phase" "$v/scripts/cal14/pin.py" \
        "$here/worker.py" "$envdir" "$@"
    test -s imports.json
    (cd "$envdir";sha256sum --quiet -c "../$phase/inputs.sha256")
)
run_t_phase tensors test
run_t_phase trial-03 solve 6 ab 128 384 384
run_t_phase trial-04 solve 6 spin 128 192 192 --extra 64 --center after-cold
run_t_phase check-ab check 6 check trial-03 "$job"
run_t_phase check-spin check 6 check trial-04 "$job"
sha256sum --quiet -c staged.sha256
echo "FINISHED $job"
