#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --output=logs/cold-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
job="$SLURM_JOB_ID"
scontrol show job -o "$job" > "logs/$job.start"
test "$SLURM_JOB_NODELIST" = example-node-384-4
mkdir tmp
export TMPDIR="$PWD/tmp" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
source /work/example/dqcp_dmrg/venv_block2/bin/activate
unset PYTHONPATH
sha256sum -c --quiet staged.sha256
cache=$(python -B -c 'import json;print(json.load(open("revision.json"))["cache"])')
cmp qa/n6/cache.sha256 "$cache/cache.sha256"
( cd "$cache";sha256sum --quiet -c cache.sha256 )
for f in v0.3.0/tests/_native_gemm.so v0.4.0/tools/env_batch/project.so;do
    test ! -e "$f"
    cp "$cache/$f" "$f"
done
sha256sum --quiet -c qa/n6/cache.sha256
sha256sum v0.3.0/tests/_native_gemm.so v0.4.0/tools/env_batch/project.so > native.sha256
sha256sum v0.4.0/scripts/calibration_speed/boundary.py > readout.sha256
cat staged.sha256 native.sha256 readout.sha256 > inputs.sha256
sha256sum --strict -c --quiet inputs.sha256
v="$PWD/v0.4.0"
s="$v/scripts"
export PYTHONPATH="$v:$v/tools:$PWD/v0.3.0:$PWD/v0.3.0/tests:$s:$s/cal14:$s/fastg:$s/physics_jt:$s/calibration:$s/coupling_n6:$s/calibration_speed:$PWD/qa/n6"
capture() {
    for tag in cold fixed_a raised_a raised_b fixed_b;do
        if [[ -d "$tag" ]];then
            find "$tag" -type f -name '*.json' -exec cp --parents -t logs -- {} +
        fi
    done
}
trap capture EXIT
order=$(python -B -c 'import json;print(json.load(open("revision.json"))["order"])')
if [[ "$order" == ladder ]];then
    for tag in fixed_a raised_a raised_b fixed_b;do
        for role in plan pair;do
            python -Bu "$s/calibration/timed.py" "$tag-$role" "$s/cal14/pin.py" "$s/warm_spectrum/confirm.py" "$role" "$tag"
        done
    done
else
    test "$order" = cold
    for role in plan pair current stress combine;do
        python -Bu "$s/calibration/timed.py" "$role" "$s/cal14/pin.py" "$s/warm_spectrum/confirm.py" "$role"
    done
fi
sha256sum --strict -c --quiet inputs.sha256
echo "FINISHED $job"
