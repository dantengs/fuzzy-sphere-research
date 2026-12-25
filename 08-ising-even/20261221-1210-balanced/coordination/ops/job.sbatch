#!/bin/bash
#SBATCH -p normal
#SBATCH --constraint=epyc9755
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --open-mode=append
set -euo pipefail
umask 077
export LC_ALL=C.UTF-8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 GOTO_NUM_THREADS=1 JULIA_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME ISING_MC_BACKEND LD_PRELOAD
BASE=/nfs/work/researcher/ising_balanced_20261221
O=/nfs/work/researcher/ising_af_gk_v3_20261220_ops
P=$O/runtime/bin/python
J=$O/fuzzified
[[ "$SLURMD_NODENAME" = example-node-384-0 && "$SLURM_CPUS_PER_TASK" = 1 ]] || exit 50
[[ $# = 1 && "$1" =~ ^[a-z0-9_]+$ ]] || exit 51
A="$BASE/jobs/$1"
cd "$BASE"
[[ -d "$A" && ! -L "$A" ]] || exit 52
mkdir -m 700 "$A/work"
exec >"$A/outer.out" 2>"$A/outer.err"
verify() {
    (cd "$BASE"
     sha256sum --quiet -c "$A/locked"
     while read -r f;do sha256sum --quiet -c "$f"; done < "$A/checks")
}
verify
read -r role snap < "$A/config"
[[ "$snap" =~ ^[a-z0-9_]+$ ]] || exit 53
SRC="$BASE/src/$snap"
cd "$A/work"
printf '%s\n' staged > ../phase
cpu=$("$P" -I -B -S -c 'import os;print(min(os.sched_getaffinity(0)))')
taskset -pc "$cpu" $$ > ../placement
printf '%s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME" "$cpu" >../identity
export JULIA_DEPOT_PATH="$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
export PYTHONDONTWRITEBYTECODE=1
jul=("$J/runtime/julia-1.11.7/bin/julia" --startup-file=no --history-file=no --compiled-modules=no --threads=1 "--project=$J/project-r4")
if [[ "$role" = build || "$role" = preflight ]];then
   R=/nfs/work/researcher/ising_native_20261221
   source "$R/staging/use_cc_v3.sh"
   export INC="$R/py-devel/usr/include/python3.9"
fi
source "$A/command"
[[ ${#cmd[@]} -ge 1 ]] || exit 54
printf '%s\0' "${cmd[@]}" >argv
rc=0
"$P" -I -B -S -c '
import os,sys,time
assert len(os.sched_getaffinity(0))==1
t=time.perf_counter_ns()
p=os.posix_spawn(sys.argv[1],sys.argv[1:],os.environ)
pid,status,usage=os.wait4(p,0)
wall=time.perf_counter_ns()-t
code=os.waitstatus_to_exitcode(status)
with open("usage","x") as f:print(code,wall,usage.ru_maxrss,file=f)
sys.exit(code if code>=0 else 128-code)
' "${cmd[@]}" </dev/null >stdout 2>stderr || rc=$?
printf '%s\n' "$rc" >exit
verify
cd "$A"
test -z "$(find work -type l -print -quit)"
find work -type f -print0|sort -z|xargs -0 sha256sum > seal
sha256sum locked config command checks identity placement >>seal
sha256sum -c --quiet seal
chmod 400 seal
if [[ "$rc" = 0 && ! -s work/stdout && ! -s work/stderr && ! -s outer.err && ! -s outer.out ]] &&
    awk 'NR!=1||NF!=3||$1!="0"||$2<=0||$3<=0{exit 1}END{if(NR!=1)exit 1}' work/usage;then
  printf '%s\n' sealed >phase
else
  printf '%s\n' failed >phase
  exit 55
fi
