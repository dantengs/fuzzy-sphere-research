#!/bin/bash
# An offline identity test of an optimized kernel. No new physical paths and no ED inputs.
set -euo pipefail
umask 077
cd /nfs/work/researcher/afdet_20261221
id=$1; N=$2; v=$3; cpus=$4; b=$5; mt=$6
for s in "$@";do [[ $s =~ ^[a-z0-9_]+$ ]];done
[[ ! -e locks/$id.plan && $id =~ [56]$ ]]
[[ $N = 5 || $N = 6 ]]
if [[ $N = 6 ]];then sha256sum -c --quiet locks/fast6;fi
prev="r${N}mc"
[[ $(cat jobs/$b/config) = "$v 1 $N build" ]]
[[ $(cat jobs/$mt/config) = "$v $cpus $N mtest" && $(cat jobs/$mt/deps) = "$b" ]]
bash src/$v/ops/verify.sh "$b" "$mt" "$prev"
for tag in fbench fsmall freplay fverify;do test ! -e jobs/$id$tag;done
{
  date -u -Iseconds
  sha256sum locks/$v.sha jobs/{$b,$mt,$prev}/seal jobs/$mt/layout
  if [[ $N = 6 ]];then sha256sum locks/fast6;fi
  echo "Offline same-path audit. No parameter or seed changes, no new measurements, no ED input."
  echo "No claim of numerical equivalence before all replay gates pass."
  echo "Verify all job seals at each stage. If any stage fails, preserve the failure and stop."
  echo "bash src/$v/ops/dispatch.sh ${id}fbench $v $cpus fbench $N $b $mt"
  echo "bash src/$v/ops/dispatch.sh ${id}fsmall $v 8 fsmall $N $b $mt ${id}fbench $prev"
  echo "bash src/$v/ops/dispatch.sh ${id}freplay $v $cpus freplay $N $b $mt ${id}fbench ${id}fsmall $prev"
  echo "bash src/$v/ops/dispatch.sh ${id}fverify $v 1 fverify $N $prev ${id}freplay"
} >locks/$id.plan
chmod 400 locks/$id.plan
sha256sum locks/$id.plan
