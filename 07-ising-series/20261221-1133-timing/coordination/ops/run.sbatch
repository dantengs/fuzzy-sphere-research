#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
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
test "$SLURMD_NODENAME" = example-node-384-0 && test "$SLURM_CPUS_PER_TASK" = 1 || exit 50
[[ "$1" =~ ^[a-z0-9_]+$ ]] || exit 51
A="$R/jobs/$1"
read -r role sector mode prior < "$A/args"
[[ "$role" =~ ^(ed|mc)$ && "$sector" =~ ^(boundary|vector)$ && "$mode" =~ ^(precheck|verify|timing)$ ]] || exit 52
[[ "$prior" =~ ^[a-z0-9_]+$ ]] || exit 53
mkdir -m 700 "$A/work"
exec >"$A/driver.out" 2>"$A/driver.err"
verify() {
    (cd "$R" && sha256sum --quiet -c "$A/inputs.sha256" && sha256sum --quiet -c "$role/lock")
    if [ "$prior" != none ];then
        (cd "$R/jobs/$prior" && test "$(cat phase)" = sealed && sha256sum --quiet -c seal)
    fi
}
verify
if [ "$prior" != none ];then
    B="$R/jobs/$prior"
    if [ "$mode" = timing ];then expected=verify;else expected=precheck;fi
    read -r pr ps pm rest <"$B/args"
    test "$pr/$ps/$pm" = "$role/$sector/$expected"
else
    test "$role/$mode" = ed/precheck || test "$role/$mode" = mc/verify || exit 54
fi
cd "$A/work"
printf '%s\n' inputs_ok > ../phase
cpuid=$("$P" -I -B -c 'import os;print(min(os.sched_getaffinity(0)))')
taskset -pc "$cpuid" $$ > ../placement
"$P" -I -B -c 'import os; assert len(os.sched_getaffinity(0))==1'
printf '%s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME" "$cpuid" > ../slurm_identity
if [ "$role" = mc ];then
    test "$mode" != precheck
    driver="$R/mc/fine.py"
    snap="$R/mc/snap"
    args=("$mode" "$sector" "$snap")
    if [ "$mode" = timing ];then args+=("$B/work/private");fi
    rc=0
    "$P" -I -B -W error "$driver" "${args[@]}" "$PWD/private" >launch.out 2>launch.err || rc=$?
    printf '%d\n' "$rc" >launch.exit
    rr=0
    "$P" -I -B -W error "$driver" read "$mode" "$sector" "$snap" "$PWD/private" >receipt.json 2>reader.err || rr=$?
    printf '%d\n' "$rr" >reader.exit
    test "$rc" = 0 && test "$rr" = 0 && test ! -s launch.out && test ! -s launch.err && test ! -s reader.err || exit 55
else
    export JULIA_DEPOT_PATH="$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
    prev=none
    if [ "$mode" = timing ];then prev="$B/work/cold";fi
    "$P" -I -B -W error "$R/ops/ed.py" "$sector" "$mode" "$J" "$prev"
fi
printf '%s\n' worker_ok > ../phase
verify
cd "$A"
test ! -s driver.out && test ! -s driver.err || exit 56
test -z "$(find work -type l -print -quit)"
find work -type f -print0 | sort -z | xargs -0 sha256sum > seal
sha256sum args inputs.sha256 placement slurm_identity >> seal
sha256sum -c --quiet seal
chmod 400 seal
printf '%s\n' sealed >phase
