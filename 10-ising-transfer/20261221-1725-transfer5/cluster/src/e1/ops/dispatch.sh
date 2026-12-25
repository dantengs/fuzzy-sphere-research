#!/bin/bash
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_transfer5_20261221
name=$1; v=$2; role=$3; shift 3
for word in "$name" "$v" "$role" "$@";do [[ $word =~ ^[a-z0-9_]+$ ]];done
d=jobs/$name
P=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python
sha256sum -c --quiet locks/$v.sha
mkdir -m 700 "$d"
printf '%s %s\n' "$v" "$role" > "$d/config"
date -u -Ins > "$d/submission"
: >"$d/deps"
: >"$d/layout"
for dep;do
  [[ $(cat "jobs/$dep/phase") = sealed ]]
  (cd jobs/"$dep" && sha256sum -c --quiet seal)
  echo "$dep" >> "$d/deps"
done
alloc=(--nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4096)
scontrol -o show node 'example-node-384-[0-4]' > "$d/inventory"
read -r count pool < <("$P" -I -B -S src/$v/ops/resources.py)
echo "free_phys=$count pool=$pool"
if [[ "$role" == mc ]];then
    echo "$pool" >"$d/layout"
    hosts=$(echo "$pool" | sed -E 's/:[0-9]+//g')
    nn=$(awk -F, '{print NF}' <<<"$hosts")
    alloc=(--nodes="$nn" --nodelist="$hosts" --mem=8192 --distribution=block:block)
    sizes=$(tr ',' '\n' <<< "$pool" | cut -d: -f2 | sort -un)
    if [[ $sizes =~ ^[0-9]+$ ]];then
      alloc+=(--ntasks="$nn" --ntasks-per-node=1 --cpus-per-task="$sizes")
    else
      alloc+=(--ntasks="$count")
    fi
fi
sha256sum "$d/config" "$d/layout" "$d/deps" "$d/inventory" "$d/submission" "locks/$v.sha" > "$d/bind"
for dep;do sha256sum "jobs/$dep/seal" >> "$d/bind";done
case "$role" in
    mc|reduce|ed|compare)
       grep -Fqx "$name $v $role $*" locks/$v.plan
       sha256sum locks/$v.plan >> "$d/bind"
       if [[ $role == compare ]];then
          test -s locks/$v.review
          sha256sum locks/$v.review >> "$d/bind"
       fi;;
    build|edtest) ;;
    *) exit 2;;
esac
chmod 400 "$d/"{config,bind,layout,deps}
sbatch --parsable -p normal --constraint=epyc9755 --hint=nomultithread "${alloc[@]}" --job-name="trans5_$name" -o "$d/scheduler.log" "src/$v/ops/job.sbatch" "$name" |tee "$d/id"
