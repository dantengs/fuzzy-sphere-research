#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-2
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
src="${VERIFY_ROOT:-.}"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/$src/v0.3.0:$PWD/$src/v0.4.0:$PWD/$src/v0.4.0/tools:$PWD"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
test "$(hostname -s)" = epyc7j13-256-2
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
export BENCH_INPUTS="$1.sha256"
sha256sum --quiet -c "$BENCH_INPUTS"
sha256sum "$BENCH_INPUTS"
testdir="${VERIFY_SCRIPTS:-v0.4.0/scripts/verify_jt}"
shift
if [[ "$1" = build ]]; then
    python -B v0.4.0/tools/verify_native/build.py
    python -B "$testdir/test_append.py"
elif [[ "$1" = mixed ]]; then
    for role in current stress; do
        python -Bu "$testdir/test_random.py" "$role"
    done
elif [[ "$1" = fixture ]]; then
    sha256sum --quiet -c fixture.sha256
    python -Bu "$testdir/fixture.py" "$2" solve
    python -Bu "$testdir/fixture.py" "$2" verify
else
    export out="replay/$SLURM_JOB_ID"
    mkdir "$out"
    n=$1
    role=$2
    if [[ "$n" = 10 ]]; then
        (cd public && sha256sum --quiet -c copy.sha256)
        grep -E "MemTotal|MemAvailable" /proc/meminfo
        test "$SLURM_CPUS_PER_TASK" -eq 16
        test "$SLURM_MEM_PER_NODE" -le 77824
        awk '/MemAvailable/ {seen=1; ok=($2 > 80*1024*1024)} END {exit !(seen && ok)}' /proc/meminfo
    fi
    shift 2
    python -B "$testdir/test_append.py"
    if [[ " $* " = *" fixed "* ]]; then
        python -B "$testdir/test_sectors.py" "$n"
    fi
    if [[ " $* " = *" half "* || " $* " = *" fixed "* || " $* " = *" cut"* ]]; then
        python -B "$testdir/test_advance.py"
    fi
    for method in "$@"; do
        python -Bu "$testdir/replay.py" "$n" "$role" "$method" "$out/$method.json"
    done
fi
date -Iseconds
echo "DONE $SLURM_JOB_ID"
