#!/bin/bash
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_block5_20261221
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
  (cd jobs/"$dep" && test ! -s scheduler.log && test ! -s outer.out && test ! -s outer.err && sha256sum -c --quiet seal)
  test "$(head -1 jobs/$dep/scheduler.receipt)" = "$(cat jobs/$dep/id)"
  grep -Fxq JobState=COMPLETED jobs/$dep/scheduler.receipt
  grep -Fxq ExitCode=0:0 jobs/$dep/scheduler.receipt
  echo "$dep" >> "$d/deps"
done
alloc=(--nodes=1 --ntasks=1 --cpus-per-task=1 --mem=4096)
scontrol -o show node | grep -E '^NodeName=example-node-384-[0-9]+ ' > "$d/inventory"
read -r count pool < <("$P" -I -B -S src/$v/ops/resources.py "$d/inventory")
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
snapshot=$v
if [[ $role = ed || $role = mc || $role = reduce ]];then
    read -r snapshot preflight < "jobs/$1/config"
    if [[ $role = ed ]];then [[ $preflight = edtest ]];else [[ $preflight = build ]];fi
    sha256sum --check --quiet "locks/$snapshot.sha"
    cmp "src/$v/ops/job.sbatch" "src/$snapshot/ops/job.sbatch"
fi
echo "$snapshot" > "$d/source"
sha256sum "$d/config" "$d/layout" "$d/source" "$d/deps" "$d/inventory" "$d/submission" "locks/$v.sha" opscheck/runtime.sha > "$d/bind"
if [[ $v != "$snapshot" ]];then sha256sum "locks/$snapshot.sha" >> "$d/bind";fi
for dep;do sha256sum "jobs/$dep/seal" "jobs/$dep/scheduler.receipt" >> "$d/bind";done
case "$role" in
    mc|reduce|ed|compare)
       grep -Fqx "$name $v $role $*" locks/$v.plan
       grep -E '^[a-f0-9]{64}  (locks|src|jobs|opscheck)/' "locks/$v.plan" | sha256sum --check --quiet -
       grep -Fxq "$(sha256sum opscheck/runtime.sha)" "locks/$v.plan"
       sha256sum -c --quiet "locks/$v.receipt"
       sha256sum locks/$v.plan >> "$d/bind"
       sha256sum locks/$v.receipt >> "$d/bind"
       if [[ $role = ed ]];then
          grep -Fxq 'sealed_before_ed=YES' locks/$v.prediction
          grep -E '^[a-f0-9]{64}  (locks|jobs)/' "locks/$v.prediction" | sha256sum --check --quiet -
          for f in locks/$v.plan locks/$v.sha jobs/{sample1,solve1}/{seal,bind,scheduler.receipt} jobs/solve1/run/{estimate.json,jackknife.tsv,prediction.lock};do
             grep -Fxq "$(sha256sum "$f")" "locks/$v.prediction"
          done
          [[ "$(cat jobs/solve1/finished)" < "$(head -1 locks/$v.prediction)" ]]
          [[ "$(head -1 locks/$v.prediction)" < "$(cat "$d/submission")" ]]
          sha256sum locks/$v.prediction >> "$d/bind"
       fi
       if [[ $role == compare ]];then
          grep -Fxq 'decision=APPROVED' "locks/$v.review"
          grep -E '^[a-f0-9]{64}  (locks|src|jobs)/' "locks/$v.review" | sha256sum --check --quiet -
          for f in locks/$v.plan locks/$v.sha locks/$v.prediction jobs/{sample1,solve1,ed1}/{seal,bind,scheduler.receipt} jobs/solve1/run/{estimate.json,jackknife.tsv,prediction.lock} jobs/ed1/run/ref/reference.json;do
              grep -Fxq "$(sha256sum "$f")" "locks/$v.review"
          done
          sha256sum locks/$v.review >> "$d/bind"
       fi;;
    build|edtest) ;;
    *) exit 2;;
esac
chmod 400 "$d/"{config,bind,layout,deps,source,inventory,submission}
sbatch --parsable -p normal --constraint=epyc9755 --hint=nomultithread "${alloc[@]}" --job-name="lcz5_$name" -o "$d/scheduler.log" "src/$snapshot/ops/job.sbatch" "$name" |tee "$d/id"
