#!/bin/bash
set -euo pipefail
umask 077
cd /nfs/work/researcher/afdet_20261221
id=$1; v=$2; cpus=$3; b=$4; t=$5
for s; do [[ $s =~ ^[a-z0-9_]+$ ]];done
[[ $id =~ 5$ && ! -e locks/$id.plan && ! -e jobs/${id}measure && ! -e jobs/${id}match ]]
[[ $(cat jobs/$b/config) = "$v 1 5 build" ]]
[[ $(cat jobs/$t/config) = "$v $cpus 5 mtest" && $(cat jobs/$t/deps) = "$b" ]]
bash src/$v/ops/verify.sh "$b" "$t" r5mc r5ed r5cmp
{
  date -u -Iseconds
  sha256sum locks/$v.sha jobs/{$b,$t,r5mc,r5ed,r5cmp}/seal jobs/$t/layout
  sha256sum src/$v/mc/plan.json src/$v/mc/paired.py
  echo "One predefined exploratory estimator. Same saved half paths only, no new samples."
  echo "Seal prediction then independent review before one access to the paired comparator."
  echo "No adjustment, pooling or continuation. Preserve all outcomes including failures."
  echo "bash src/$v/ops/dispatch.sh ${id}measure $v $cpus measure 5 $b $t r5mc"
  echo "bash src/$v/ops/dispatch.sh ${id}match $v 1 match 5 r5mc ${id}measure r5ed r5cmp"
} >locks/$id.plan
chmod 400 locks/$id.plan
sha256sum locks/$id.plan
