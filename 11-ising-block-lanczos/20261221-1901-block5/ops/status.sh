#!/bin/bash
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_block5_20261221
for j in "$@";do
 [[ "$j" =~ ^[a-z0-9_]+$ ]]
 dir=jobs/$j
 id=$(cat "$dir/id")
 echo "$j $id"
 info=$(scontrol show -o job "$id" 2>/dev/null | tr ' ' '\n' | grep -E '^(JobState|RunTime|SubmitTime|StartTime|EndTime|NodeList|NumCPUs|ExitCode)=' || true)
 if [[ -n $info ]];then echo "$info"; elif [[ -s $dir/scheduler.receipt ]];then cat "$dir/scheduler.receipt";fi
 if [[ -f "$dir/phase" && $(cat "$dir/phase") == sealed ]];then
   (cd "$dir"; sha256sum -c --quiet seal;sha256sum seal)
   sha256sum -c --quiet "$dir/bind"
   if grep -Fxq 'JobState=COMPLETED' <<< "$info" && grep -Fxq 'ExitCode=0:0' <<< "$info" && [[ ! -e $dir/scheduler.receipt ]];then
     { echo "$id"; echo "$info"; } > "$dir/scheduler.receipt.new"
     chmod 400 "$dir/scheduler.receipt.new"
     mv -n "$dir/scheduler.receipt.new" "$dir/scheduler.receipt"
   fi
   echo sealed
 else
   echo unsealed
 fi
done
