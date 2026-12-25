#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --open-mode=append
set -euo pipefail
umask 077
base=/nfs/work/researcher/afdet_20261221
O=/nfs/work/researcher/ising_af_gk_v3_20261220_ops
R=/nfs/work/researcher/ising_native_20261221
J=$O/fuzzified
P=$O/runtime/bin/python
export JULIA_DEPOT_PATH="$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export LC_ALL=C.UTF-8 OMP_DYNAMIC=FALSE PYTHONDONTWRITEBYTECODE=1
unset PYTHONHOME PYTHONPATH LD_PRELOAD
jul=("$J/runtime/julia-1.11.7/bin/julia" --startup-file=no --history-file=no --compiled-modules=no --threads=1 "--project=$J/project-r4")
cd "$base"
[[ "$1" =~ ^[a-z0-9_]+$ && "$SLURMD_NODENAME" =~ ^example-node-384-[0-9]+$ ]]
a=$base/jobs/$1
mkdir -m 700 "$a/run"
exec >"$a/outer.out" 2>"$a/outer.err"
read -r version cores N role <"$a/config"
[[ "$version" =~ ^[a-z0-9_]+$ ]]
if [[ -f "$a/layout" ]];then
  (( SLURM_NTASKS * ${SLURM_CPUS_PER_TASK:-1} == cores ))
else
  [[ $cores = "$SLURM_CPUS_PER_TASK" && $SLURM_JOB_NUM_NODES = 1 ]]
fi
[[ "$N" =~ ^[0-9]+$ && "$role" =~ ^[a-z0-9_]+$ ]]
src=$base/src/$version
cmp -s "$a/command" "$src/ops/$role.sh"
verify(){
 ( cd "$base"
   sha256sum -c --quiet "$a/bind"
   sha256sum -c --quiet "locks/$version.sha"
   while read -r prereq; do
     [[ "$prereq" =~ ^[a-z0-9_]+$ && $(cat jobs/$prereq/phase) = sealed ]]
     (cd jobs/"$prereq";sha256sum -c --quiet seal)
   done < "$a/deps" )
}
verify
echo started > "$a/phase"
export OMP_NUM_THREADS=$cores OMP_PROC_BIND=spread OMP_PLACES=cores
case $role in
  mtest|fbench|fsmall|freplay)
    ulimit -S -s 65536
    export OMP_STACKSIZE=32M;;
esac
# Limit a single-thread allocation to a single hardware thread.
if [[ $cores = 1 ]];then
   cpu=$("$P" -I -B -S -c 'import os;print(min(os.sched_getaffinity(0)))')
   taskset -pc "$cpu" $$ > "$a/placement"
else
   taskset -pc $$ > "$a/placement"
fi
date -Iseconds > "$a/identity"
printf '%s %s %s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME" "$cores" >>"$a/identity"
cd "$a/run"
meter(){
 local which="$1"
 "$P" -I -B -S "$src/ops/meter.py" "$@" </dev/null >"$which.stdout" 2>"$which.stderr"
 [[ ! -s $which.stdout && ! -s $which.stderr ]]
}
if [[ -f $a/layout ]]; then
  export AF_BASE="$base" AF_A="$a" AF_SRC="$src" AF_N="$N" AF_P="$P"
  export OMP_NUM_THREADS=1
fi
source "$a/command"
verify
cd "$a"
[[ ! -s outer.out && ! -s outer.err && -z $(find run -type l -print -quit) ]]
find run -type f -print0 | sort -z | xargs -0 -r sha256sum > seal
date -Iseconds >finished
sha256sum identity finished config deps bind command placement outer.out outer.err >>seal
sha256sum -c --quiet seal
chmod -R a-w run
chmod 400 seal
echo sealed > phase
