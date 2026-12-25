#!/bin/bash
#SBATCH --constraint=epyc9755
#SBATCH --hint=nomultithread
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=perf-%j.out
set -euo pipefail
umask 077
ulimit -c 0
sha256sum --quiet -c inputs.sha256
export PYTHONPATH="$PWD" PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1
export PATH=/work/example/dqcp_dmrg/venv_block2/bin:$PATH
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_MAX_ACTIVE_LEVELS=2
n=$1
role=$2
shift 2
(( $# > 0 ))
if (( $# > 1 )) && [[ " $* " == *" tmpfs "* ]]; then
    echo "tmpfs requires its own job for memory accounting" >&2
    exit 2
fi
for case in "$@"; do
    dir="open-$SLURM_JOB_ID-$case"
    mkdir "$dir"
    python -B tests/perf_plan.py "$n" "$case" > "$dir/plan.json"
    MKL_NUM_THREADS=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["config"]["n_mkl_threads"])' "$dir/plan.json")
    export MKL_NUM_THREADS
    echo "$dir $n $role $SLURMD_NODENAME"
    python -B -m fsdmrg.profile_scan time "$dir/full.time" python -Bu tests/perf_run.py run "$n" "$case" "$role" "$dir" > "$dir/full.log" 2>&1
    report_status=0
    python -B tests/perf_run.py report "$n" "$case" "$role" "$dir" || report_status=$?
    if (( $# == 1 )); then
        peak=/sys/fs/cgroup$(cut -d: -f3 /proc/self/cgroup)/memory.peak
        if [[ -r $peak ]]; then cat "$peak" > "$dir/cgroup_peak_bytes"; fi
    fi
    if (( report_status )); then exit "$report_status"; fi
done
echo COMPLETE
