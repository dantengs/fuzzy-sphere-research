#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --nodelist=example-node-384-2
#SBATCH --cpus-per-task=16
#SBATCH --output=logs/mean-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
job="$SLURM_JOB_ID"
scontrol show job -o "$job" >"logs/$job.start"
test "$SLURM_JOB_NODELIST" = example-node-384-2
test "$SLURM_CPUS_PER_TASK" -eq 16
test "$SLURM_MEM_PER_NODE" -le 65536
parent="$1"
case "$parent" in
    44752|44754) order=(ab spin) ;;
    44753|44759) order=(spin ab) ;;
    *) exit 2 ;;
esac
source /work/example/dqcp_dmrg/venv_block2/bin/activate
unset PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=16 OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
mkdir mean tmp
export TMPDIR="$PWD/tmp"
base="$PWD/v0.4.0/scripts"
here="$base/spin5_t_readout"
cat revision.json
sha256sum --quiet -c staged.sha256
python -B "$base/spin5_t/stage.py" --out snapshot
cat staged.sha256 >inputs.sha256
sed 's|  |  snapshot/|' snapshot/source.sha256 >>inputs.sha256
sha256sum --quiet -c inputs.sha256
v="$PWD/snapshot/v0.4.0"
for method in "${order[@]}";do
    python -Bu "$v/scripts/calibration/timed.py" "$method" "$v/scripts/cal14/pin.py" \
        "$here/measure.py" "$parent" "$method"
    test -s "mean/$method.json"
    sha256sum --quiet -c inputs.sha256
done
echo "FINISHED $job"
