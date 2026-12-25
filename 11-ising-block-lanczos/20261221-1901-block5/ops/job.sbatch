#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --open-mode=append
set -euo pipefail
umask 077
base=/nfs/work/researcher/ising_block5_20261221
O=/nfs/work/researcher/ising_af_gk_v3_20261220_ops
R=/nfs/work/researcher/ising_native_20261221
J=$O/fuzzified
P=$O/runtime/bin/python
export JULIA_DEPOT_PATH="$J/depot-r4" JULIA_LOAD_PATH=@:@stdlib JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export LC_ALL=C.UTF-8 OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONHOME PYTHONPATH LD_PRELOAD
jul=("$J/runtime/julia-1.11.7/bin/julia" --startup-file=no --history-file=no --compiled-modules=no --threads=1 "--project=$J/project-r4")
cd "$base"
[[ "$1" =~ ^[a-z0-9_]+$ && "$SLURMD_NODENAME" =~ ^example-node-384-[0-9]+$ ]]
a=$base/jobs/$1
mkdir -m 700 "$a/run"
exec >"$a/outer.out" 2>"$a/outer.err"
read -r version role <"$a/config"
snapshot=$(cat "$a/source")
src=$base/src/$snapshot
verify(){
 ( cd "$base"
   sha256sum -c --quiet "$a/bind"
   sha256sum -c --quiet opscheck/runtime.sha
   sha256sum -c --quiet "locks/$snapshot.sha"
   while read -r prereq; do
     [[ "$prereq" =~ ^[a-z0-9_]+$ && $(cat jobs/$prereq/phase) = sealed ]]
     # The submitter verified every prerequisite output. On the ED node
     # validate only the bound MC seal, never open any MC output.
     if [[ $role = ed && $prereq = solve* ]];then continue;fi
     (cd jobs/"$prereq";sha256sum -c --quiet seal)
   done < "$a/deps" )
}
verify
echo started > "$a/phase"
date -u -Ins > "$a/identity"
printf '%s %s %s %s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME" "$SLURM_JOB_CPUS_PER_NODE" "$SLURM_JOB_NODELIST" >>"$a/identity"
if [[ ! -s $a/layout ]];then
  cpu=$("$P" -I -B -S -c 'import os;print(min(os.sched_getaffinity(0)))')
  taskset -pc "$cpu" $$ > "$a/placement"
fi
ulimit -c 0
cd "$a/run"
meter(){
 local which="$1"
 "$P" -I -B -S "$src/ops/meter.py" "$@" </dev/null >"$which.stdout" 2>"$which.stderr"
 [[ ! -s $which.stdout && ! -s $which.stderr ]]
}
mapfile -t dep < "$a/deps"
case "$role" in
 build)
    source "$R/staging/use_cc_v3.sh"
    g++ --version > compiler.version
    for exe in paths reduce; do
        test -s "$src/mc/$exe.cpp"
        g++ -std=c++17 -Wall -Wextra -O3 -march=native -fopenmp -fno-math-errno -c "$src/mc/$exe.cpp" -o "$T/$exe.o" >>build.log 2>&1
        g++ "$T/$exe.o" /usr/lib64/libpthread.so.0 /usr/lib64/libgomp.so.1 -o "$exe" >>build.log 2>&1
        meter "test_$exe" "$PWD/$exe" --test
    done
    "$P" -I -B -S -c 'import sys;print(sys.version)' >python.version
    meter compare_test "$P" -I -B -S "$src/ops/compare.py" --test
    meter schema_test "$P" -I -B -S "$src/ops/compare.py" --validate synthetic.estimate.json
    test -s prediction.lock;;
 edtest) meter test "${jul[@]}" "$src/ed/run.jl" selftest ref 5
         test -s ref/selftest.ok;;
 mc)
    export AF_BASE="$base" AF_A="$a" AF_SRC="$src" AF_P="$P"
    "$P" -I -B -S "$src/ops/pool.py"
    test -s usage/mc.json;;
 reduce)
    solver=$base/jobs/${dep[0]}/run/reduce
    meter reduce "$solver" "$base/jobs/${dep[1]}/run"/part.*.tsv
    test -s estimate.json
    test -s jackknife.tsv
    meter validate "$P" -I -B "$src/ops/compare.py" --validate estimate.json
    test -s prediction.lock;;
 ed) meter ed "${jul[@]}" "$src/ed/run.jl" warm ref 5
     test -s ref/reference.json;;
 compare) meter cmp "$P" -I -B "$src/ops/compare.py" "$base/jobs/${dep[0]}/run/estimate.json" "$base/jobs/${dep[1]}/run/ref/reference.json"
          test -s comparison.json;;
 *) exit 2;;
esac
verify
cd "$a"
[[ ! -s outer.out && ! -s outer.err && -z $(find run -type l -print -quit) ]]
find run -type f -print0 | sort -z | xargs -0 -r sha256sum > seal
date -u -Ins >finished
sha256sum identity finished config deps bind layout outer.out outer.err >>seal
sha256sum -c --quiet seal
chmod -R a-w run
chmod 400 seal
echo sealed > phase
