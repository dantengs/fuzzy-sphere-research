#!/bin/bash
# Status-only check. Never print solver data, internal diagnostics or streams.
set -eu
cd /nfs/work/researcher/afdet_20261221
for j in "$@";do
  [[ "$j" =~ ^[a-z0-9_]+$ ]]
  (cd "jobs/$j"
   [[ $(cat phase) = sealed && ! -s scheduler.log ]]
   sha256sum -c --quiet seal
   sha256sum seal
   read -r ver n N role < config
   [[ "$ver" =~ ^[a-z0-9_]+$ ]]
   jid=$(cat id)
   read -r submitted host cores < <(tail -n1 identity)
   [[ "$submitted" = "$jid" && "$host" =~ ^example-node-384-[0-9]+$ && "$cores" = "$n" ]]
   if test -f layout;then
     [[ $(head -c ${#host} layout) = "$host" ]]
   fi
   cmp -s command "../../src/$ver/ops/$role.sh"
   echo "$j $jid $host $cores $ver $N $role"
   cat deps
   cd ../..
   sha256sum -c --quiet "jobs/$j/bind"
   sha256sum -c --quiet "locks/$ver.sha")
done
