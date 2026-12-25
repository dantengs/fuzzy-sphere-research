#!/bin/bash
# Status-only check. Never print solver data, internal diagnostics or streams.
set -eu
cd /nfs/work/researcher/ising_af5_gk_20261221
for j in "$@";do
  [[ "$j" =~ ^[a-z0-9_]+$ ]]
  (cd "jobs/$j"
   [[ $(cat phase) = sealed && ! -s scheduler.log ]]
   sha256sum -c --quiet seal
   sha256sum seal
   read -r ver n < config
   [[ "$ver" =~ ^[a-z0-9_]+$ ]]
   jid=$(cat id)
   read -r submitted host cores < <(tail -n1 identity)
   [[ "$submitted" = "$jid" && "$host" = example-node-384-0 && "$cores" = "$n" ]]
   echo "$j $jid $host $cores $ver"
   cat deps
   cd ../..
   sha256sum -c --quiet "jobs/$j/bind"
   sha256sum -c --quiet "locks/$ver.sha")
done
