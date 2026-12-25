#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodelist=example-node-384-0
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --open-mode=append
set -euo pipefail
umask 077
export LC_ALL=C.UTF-8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 GOTO_NUM_THREADS=1 JULIA_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME ISING_MC_BACKEND LD_PRELOAD
R=/nfs/work/researcher/ising_timing_20261221
O=/nfs/work/researcher/ising_af_gk_v3_20261220_ops
P=$O/runtime/bin/python
J=$O/fuzzified
cd "$R"
[[ "$SLURMD_NODENAME" = example-node-384-0 && "$SLURM_CPUS_PER_TASK" = 1 ]] || exit 50
[[ $# = 1 && "${1-}" =~ ^[a-z0-9_]+$ ]] || exit 51
A="$R/jobs/$1"
[[ -d "$A" && ! -L "$A" ]] || exit 51
mkdir -m 700 "$A/work"
exec >"$A/driver.out" 2>"$A/driver.err"
mapfile -t request <"$A/args"
[[ ${#request[@]} = 1 ]] || exit 52
case "${request[0]}" in
    "mc boundary"|"mc vector"|"ed boundary"|"ed vector"|"ed dense") ;;
    *) exit 52 ;;
esac
read -r role sector <<<"${request[0]}"
sha256sum "$A/args" "$A/inputs.sha256" "$role/lock" >"$A/input-lock"
verify() {
    (cd "$R" && sha256sum --quiet -c "$A/input-lock" &&
        sha256sum --quiet -c "$A/inputs.sha256" && sha256sum --quiet -c "$role/lock")
}
verify
cd "$A/work"
printf '%s\n' inputs_ok >../phase
cpuid=$("$P" -I -B -c 'import os;print(min(os.sched_getaffinity(0)))')
taskset -pc "$cpuid" $$ >../placement
"$P" -I -B -c 'import os; assert len(os.sched_getaffinity(0))==1'
printf '%s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME" "$cpuid" >../slurm_identity
if [[ "$role" = mc ]]; then
    cmd=("$P" -B -E -s "$R/mc/snap/build-1/candidate/$sector.py" fine "$PWD/cold")
else
    export JULIA_DEPOT_PATH="$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
    cmd=("$J/runtime/julia-1.11.7/bin/julia" --startup-file=no --history-file=no
         --compiled-modules=no --threads=1 "--project=$J/project-r4")
    case "$sector" in
        boundary) cmd+=("$R/ed/boundary/onegap.jl" "$PWD/cold" 4b38d211788554bb598158ecfc089fcd439865bc 2) ;;
        vector) cmd+=("$R/ed/vector/vector.jl" "$PWD/cold" d138b4d0245e42770053b0930b866b59e44241ef 2) ;;
        dense) cmd+=("$R/ops/dense.jl" "$R/ed/boundary/model.jl" "$PWD/cold") ;;
    esac
fi
printf '%s\0' "${cmd[@]}" >argv
# Measure one direct process only. All checks stay outside this interval.
rc=0
if [[ -x /usr/bin/time ]]; then
    printf '%s\n' gnu_time >method
    /usr/bin/time -f '%M' -o peak_kib -- "${cmd[@]}" </dev/null >launch.out 2>launch.err || rc=$?
else
    printf '%s\n' wait4 >method
    "$P" -I -B -S -c '
import os, sys
pid = os.posix_spawn(sys.argv[1], sys.argv[1:], os.environ)
_, status, usage = os.wait4(pid, 0)
with open("peak_kib", "x") as out:
    print(usage.ru_maxrss, file=out)
code = os.waitstatus_to_exitcode(status)
sys.exit(code if code >= 0 else 128-code)
' "${cmd[@]}" </dev/null >launch.out 2>launch.err || rc=$?
fi
printf '%d\n' "$rc" >launch.exit
verify
cd "$A"
test -z "$(find work -type l -print -quit)"
find work -type f -print0 | sort -z | xargs -0 sha256sum >seal
sha256sum args inputs.sha256 input-lock placement slurm_identity driver.out driver.err >>seal
sha256sum -c --quiet seal
chmod 400 seal
if [[ "$rc" = 0 && -d work/cold && ! -s driver.out && ! -s driver.err &&
      ! -s work/launch.out && ! -s work/launch.err ]] &&
        awk 'NR != 1 || $0 !~ /^[1-9][0-9]*$/ {exit 1} END {if (NR != 1) exit 1}' work/peak_kib; then
    printf '%s\n' sealed >phase
else
    printf '%s\n' failed >phase
    exit 55
fi
