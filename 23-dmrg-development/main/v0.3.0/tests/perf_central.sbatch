#!/bin/bash
#SBATCH --constraint=epyc9755
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH -B 1:128:1
#SBATCH --distribution=block:block
#SBATCH --mem=32G
#SBATCH --output=central-%j.out
set -euo pipefail
umask 077
ulimit -c 0
export PERF_CENTRAL="${3:-native}" SLURM_TMPDIR=/tmp
export PERF_RETAIN="${4:-}"
if [[ $PERF_CENTRAL == locality || $PERF_CENTRAL == xcheck ]]; then
    export PERF_RETAIN=""
fi
export PERF_SOCKET_ID="${PERF_SOCKET_ID:-1}"
if [[ $PERF_SOCKET_ID == allocated && $PERF_CENTRAL =~ ^(native|scanx|scanorder|scanboth|xcheck|davtrace)$ && $1 =~ ^[78]$ && $2 == core32 ]]; then
    PERF_SOCKET_ID=$(python3 -B - <<'PY'
import os
from pathlib import Path
socket, = {int(Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/physical_package_id").read_text())
           for cpu in os.sched_getaffinity(0)}
print(socket)
PY
)
fi
[[ $PERF_SOCKET_ID =~ ^[01]$ ]]
if [[ $PERF_CENTRAL == band || $PERF_CENTRAL == scanband || $PERF_CENTRAL == scanright ]]; then
    [[ $1 =~ ^[78]$ && $2 == core32 ]]
    unset BLIS_JC_NT BLIS_IC_NT BLIS_JR_NT BLIS_IR_NT BLIS_PC_NT
    export BLIS_NUM_THREADS=1
fi
if [[ $PERF_CENTRAL == xsmm || $PERF_CENTRAL == scanxsmm ]]; then
    [[ $1 =~ ^[78]$ && $2 == core32 ]]
    unset LIBXSMM_TARGET LIBXSMM_VERBOSE
fi
if [[ -n $PERF_RETAIN ]]; then
    # perf_plan.case_config checks the allowed keep counts for each capacity.
    [[ $PERF_CENTRAL == native && $1 =~ ^[78]$ && $2 =~ ^(core32|dav24)$ ]]
fi
export PATH=/work/example/dqcp_dmrg/venv_block2/bin:$PATH
sha256sum --quiet -c inputs.sha256
cpus=$(python -B - <<'PY'
import os, shutil
from pathlib import Path
cores = {}
for c in sorted(os.sched_getaffinity(0)):
    root = Path(f"/sys/devices/system/cpu/cpu{c}/topology")
    if int((root/"physical_package_id").read_text()) != int(os.environ["PERF_SOCKET_ID"]):
        raise ValueError("outside selected socket")
    cores.setdefault((root/"thread_siblings_list").read_text(), c)
if len(cores) != 32 or shutil.disk_usage("/tmp").free < (24 << 30):
    raise ValueError("check affinity or local scratch space")
print(",".join(map(str, cores.values())))
PY
)
echo "$SLURMD_NODENAME $PERF_CENTRAL $1 $2 $cpus"
export OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE
if [[ $PERF_CENTRAL == locality || $PERF_CENTRAL == xcheck ]]; then
    [[ $1 =~ ^[78]$ && $2 == core32 && -n $4 ]]
    export PYTHONPATH="$PWD" PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_MAX_ACTIVE_LEVELS=2
    exec taskset -c "$cpus" python -Bu tests/perf_locality.py "$1" "$4"
fi
exec taskset -c "$cpus" bash tests/perf.sbatch "$1" pair "$2"
