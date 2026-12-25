#!/bin/bash
# Second targeted pilot. Reuse the unchanged, independently sealed ED benchmark.
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_af5_gk_20261221
id=$1; m=$2; build=$3; check=$4; e=ed2
for v;do [[ "$v" =~ ^[a-z0-9_]+$ ]];done
[[ ! -e locks/$id.plan ]]
for job in "$build" "$check";do [[ $(cut -d' ' -f1 jobs/$job/config) = "$m" ]];done
[[ $(cat jobs/$check/deps) = "$build" ]]
echo 'f68442ba57374c3ada2f7cce4e0ad45cbf944a7d1285dc4caf5fcfa94c624307  jobs/a1ed/seal' |sha256sum -c --quiet -
for ver in "$m" "$e";do sha256sum --quiet -c locks/$ver.sha;done
bash src/$m/ops/verify.sh "$build" "$check" a1ed
test -s src/$m/mc/plan.json
{
 date -u -Iseconds
 sha256sum locks/$m.sha locks/ed2.sha jobs/{$build,$check,a1ed}/seal
 sha256sum src/$m/mc/* src/ed2/ed/*
 echo "MC: bash src/$m/ops/dispatch.sh ${id}mc $m 16 mcrun $build $check"
 echo "ED unchanged sealed benchmark: a1ed"
 echo "REVIEW then compare: bash src/$m/ops/dispatch.sh ${id}cmp $m 1 compare ${id}mc a1ed"
 echo "Targeted independent v2 pilot. No pooling, no change of scope, no sample extension."
 echo "Only status, resource allocation, verification of hashes before release. Review before compare."
 echo "Wall clock (incl. startup, output and analysis), CPU time and max per-process RSS via wait4."
 echo "ED cold process contains first solve plus warm solve. Warm solver separately in reference."
 echo "Preserve failed attempts. Re-review fixes with a new attempt ID."
} > locks/$id.plan
chmod 400 locks/$id.plan
sha256sum locks/$id.plan
