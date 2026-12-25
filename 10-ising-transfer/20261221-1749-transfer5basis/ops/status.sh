#!/bin/bash
set -eu
cd /nfs/work/researcher/ising_transfer5basis_20261221
for j in "$@";do
 [[ "$j" =~ ^[a-z0-9_]+$ ]]
 dir=jobs/$j
 id=$(cat "$dir/id")
 echo "$j $id"
 scontrol show -o job "$id" 2>/dev/null | tr ' ' '\n' | grep -E '^(JobState|RunTime|SubmitTime|StartTime|EndTime|NodeList|NumCPUs|ExitCode)=' || true
 if [[ -f "$dir/phase" && $(cat "$dir/phase") == sealed ]];then
   (cd "$dir"; sha256sum -c --quiet seal;sha256sum seal)
   sha256sum -c --quiet "$dir/bind"
   echo sealed
 else
   echo unsealed
 fi
done
