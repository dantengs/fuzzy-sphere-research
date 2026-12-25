#!/bin/bash
set -eu
cd /nfs/work/researcher/ising_transfer3_20261221
for j in "$@";do
 [[ "$j" =~ ^[a-z0-9_]+$ ]]
 dir=jobs/$j
 id=$(cat "$dir/id")
 echo "$j $id"
 sacct -X -j "$id" -P -n -o 'State,ExitCode,NodeList,AllocCPUS,Elapsed,TotalCPU,Submit,Start,End'
 if [[ -f "$dir/phase" && $(cat "$dir/phase") == sealed ]];then
   (cd "$dir"; sha256sum -c --quiet seal;sha256sum seal)
   sha256sum -c --quiet "$dir/bind"
   echo sealed
 else
   echo unsealed
 fi
done
