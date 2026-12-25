#!/bin/bash
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_block5_20261221
v=$1; tree=$2; bid=$3; eid=$4
[[ $v =~ ^v[0-9]+$ && $tree =~ ^[a-f0-9]{40}$ && $bid =~ ^build[0-9]+$ && $eid =~ ^edcheck[0-9]+$ ]]
[[ ! -e locks/$v.plan && ! -e jobs/sample1 && ! -e jobs/solve1 && ! -e jobs/ed1 ]]
sha256sum --quiet -c locks/$v.sha
for j in "$bid" "$eid";do
   test "$(cat jobs/$j/phase)" = sealed
   (cd jobs/$j; test ! -s outer.out;test ! -s outer.err;test ! -s scheduler.log;sha256sum --quiet -c seal)
   sha256sum --quiet -c jobs/$j/bind
   test "$(head -1 jobs/$j/scheduler.receipt)" = "$(cat jobs/$j/id)"
   grep -Fxq 'ExitCode=0:0' jobs/$j/scheduler.receipt
   grep -Fxq 'JobState=COMPLETED' jobs/$j/scheduler.receipt
done
read -r bv br <jobs/$bid/config
read -r ev er <jobs/$eid/config
[[ $br = build && $er = edtest && $bv != "$ev" ]]
[[ -d src/$bv/mc && ! -e src/$bv/ed && -d src/$ev/ed && ! -e src/$ev/mc ]]
test ! -e src/$ev/ops/compare.py
for x in src/$v/mc/* src/$v/ops/*;do
  cmp "$x" "src/$bv/${x#src/$v/}"
done
for x in src/$v/ed/*.jl src/$v/ops/{dispatch.sh,freeze.sh,job.sbatch,meter.py,pool.py,resources.py,status.sh};do
  cmp "$x" "src/$ev/${x#src/$v/}"
done
test -s jobs/$bid/run/paths
test -s jobs/$bid/run/reduce
test -s jobs/$bid/run/prediction.lock
test -s jobs/$bid/run/synthetic.estimate.json
test -s jobs/$eid/run/ref/selftest.ok
grep -Fxq 'source_review=APPROVED' locks/$v.preflight
sha256sum --quiet -c opscheck/runtime.sha
{
date -u -Ins
echo "N=5 L=0 X=+1 block5 git tree $tree. Two-operator projector QMC and block Lanczos."
sha256sum locks/$v.sha locks/$bv.sha locks/$ev.sha src/$v/mc/plan.json jobs/$bid/seal jobs/$eid/seal src/$v/ops/compare.py
sha256sum jobs/{$bid,$eid}/{scheduler.receipt,bind} locks/$v.preflight
sha256sum opscheck/runtime.sha
echo "sample1 $v mc $bid"
echo "solve1 $v reduce $bid sample1"
echo "ed1 $v ed $eid solve1"
echo "reveal1 $v compare solve1 ed1"
echo 'MC and all statistics sealed before submission of reference. Independent blinded audit before release.'
echo 'Only raw status and accounting until then. No physical replay, tuning, block deletion or sample extension.'
echo 'One shared cohort of 8192 independent IDs. Orders m=1,2 and two operators. No prior outputs as inputs.'
echo 'Separate MC and ED source snapshots. Prior results known to coordinator. Clean solver, reference and review contexts. Same account, no OS security boundary.'
echo 'Report shared sample cost and joint reduction. wait4 maximum RSS for scientific workers and sum of per-host peaks as an upper bound. Job cgroup.peak includes auxiliary processes and cache, observed at process exit.'
echo 'All projected spectral predictions and residual intervals sealed before reference. Exact finite-subspace diagnostics and true eigenvalues are distinct targets.'
echo 'Report same-index and any-eigenvalue hits separately. Preserve failures, unresolved levels and infinite endpoints. One realization does not establish nominal coverage.'
} > locks/$v.plan
chmod 400 locks/$v.plan
sha256sum locks/$v.plan | tee locks/$v.receipt
chmod 400 locks/$v.receipt
