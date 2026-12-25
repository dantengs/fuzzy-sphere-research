#!/bin/bash
# Lock one size after approved preflight runs. Does not launch jobs.
set -euo pipefail
umask 077
cd /nfs/work/researcher/afdet_20261221
id=$1; N=$2; m=$3; e=$4; cpus=$5; build=$6; mt=$7; et=$8
for v;do [[ "$v" =~ ^[a-z0-9_]+$ ]];done
[[ "$id" =~ [0-9]$ && ! -e locks/$id.plan ]]
[[ "$N" == 5 || ( "$N" == 6 && -s locks/allow6 ) ]]
[[ $(cat jobs/$build/config) = "$m 1 $N build" ]]
[[ $(cat jobs/$mt/config) = "$m $cpus $N mtest" && $(cat jobs/$mt/deps) = "$build" ]]
[[ $(cat jobs/$et/config) = "$e 1 $N edtest" ]]
[[ ! -e jobs/${id}mc && ! -e jobs/${id}ed && ! -e jobs/${id}cmp ]]
test -s src/$m/mc/plan.json
bash src/$m/ops/verify.sh "$build" "$mt" "$et"
{
  date -u -Iseconds
  sha256sum locks/{$m,$e}.sha jobs/{$build,$mt,$et}/seal
  sha256sum jobs/$mt/layout
  echo "Pool layout $(cat jobs/$mt/layout) with 8192 MiB requested per node."
  if test "$N" = 6;then sha256sum locks/allow6;fi
  sha256sum src/$m/mc/plan.json src/$m/mc/compare.py src/$e/ed/run.jl
  echo "bash src/$m/ops/dispatch.sh ${id}mc $m $cpus mcrun $N $build $mt"
  echo "bash src/$e/ops/dispatch.sh ${id}ed $e 1 edrun $N $et"
  echo "bash src/$m/ops/dispatch.sh ${id}cmp $m 1 compare $N ${id}mc ${id}ed"
  echo "One locked ensemble. No pooling, seed changes, or optional sampling extension."
  echo "Finish and seal the MC estimate before submitting the independent ED reference."
  echo "Independent review of sealed jobs before machine comparison. Preserve failures."
  echo "Infrastructure exception only: new attempt ID, reviewed fix and exact frozen inputs."
  echo "Wall for parallel region includes launching all workers and gathering the results."
  echo "Use wait4 for each child process, report maximum worker RSS and sum upper bound separately."
  echo "ED process includes cold and warm solves. Also report warm solve time separately."
  echo "Apply same 18 checks, gap and both root budgets. Release N=6 only after N=5 passes."
} >locks/$id.plan
chmod 400 locks/$id.plan
sha256sum locks/$id.plan
