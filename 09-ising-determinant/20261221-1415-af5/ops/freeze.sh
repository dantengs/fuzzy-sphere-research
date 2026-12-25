#!/bin/bash
# Bind previously tested binaries, production commands, threads and statistics.
# Usage: bash src/$mc/ops/freeze.sh run_id mc build check ed edcheck
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_af5_gk_20261221
id=$1; m=$2; build=$3; check=$4; e=$5; etest=$6
for v;do [[ "$v" =~ ^[a-z0-9_]+$ ]];done
[[ ! -e locks/$id.plan ]]
for job in "$build" "$check";do [[ $(cut -d' ' -f1 jobs/$job/config) = "$m" ]];done
[[ $(cat jobs/$check/deps) = "$build" && $(cut -d' ' -f1 jobs/$etest/config) = "$e" ]]
for ver in "$m" "$e";do sha256sum --quiet -c locks/$ver.sha;done
bash src/$m/ops/verify.sh "$build" "$check" "$etest"
test -s src/$m/mc/plan.json
{
 date -u -Iseconds
 sha256sum locks/$m.sha locks/$e.sha jobs/{$build,$check,$etest}/seal
 sha256sum src/$m/mc/* src/$e/ed/*
 echo "MC: bash src/$m/ops/dispatch.sh ${id}mc $m 16 mcrun $build $check"
 echo "ED: bash src/$e/ops/dispatch.sh ${id}ed $e 1 edrun $etest"
 echo "REVIEW then compare: bash src/$m/ops/dispatch.sh ${id}cmp $m 1 compare ${id}mc ${id}ed"
 echo "Single fixed pilot. Both seals must be independently reviewed before comparison."
 echo "Only status, resource allocation, verification of hashes before release. No sampling extension."
 echo "Wall clock (incl. startup, output and analysis), CPU time and max per-process RSS via wait4."
 echo "ED cold process contains first solve plus warm solve. Warm solver separately in reference."
 echo "No changes based on hidden outputs. Preserve failed attempts. Re-review fixes with a new ID."
} > locks/$id.plan
chmod 400 locks/$id.plan
sha256sum locks/$id.plan
