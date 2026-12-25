#!/bin/bash
# Run on ResearchCluster only. The command file is supplied by the frozen source.
set -euo pipefail
umask 077
cd /nfs/work/researcher/afdet_20261221
name=$1; version=$2; cores=$3; role=$4; N=$5; shift 5
[[ $name =~ ^[a-z0-9_]+$ && $version =~ ^[a-z0-9_]+$ && $role =~ ^[a-z0-9_]+$ ]]
[[ "$cores" =~ ^[1-9][0-9]*$ && "$N" =~ ^[0-9]+$ ]]
[[ "$N" == 5 || ( "$N" == 6 && -s locks/allow6 ) ]]
if [[ "$N" == 6 ]];then sha256sum --quiet -c locks/allow6;fi
alloc=(--cpus-per-task="$cores" --mem=4096)
if [[ $role = mcrun || $role = mtest || $role = poolprobe ]];then
   P=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python
   read -r count pool < <("$P" -I -B -S src/$version/ops/resources.py)
   [[ "$count" = "$cores" ]]
   if [[ $role = mcrun ]];then
      [[ $(cat "jobs/${!#}/layout") = "$pool" ]]
   fi
   hosts=$(echo "$pool"| sed -E 's/:[0-9]+//g')
   nn=$(awk -F, '{print NF}' <<< "$hosts")
   alloc=(--nodes="$nn" --nodelist="$hosts" --mem=8192 --distribution=block:block)
   # Match an OpenMP step to the job shape when hosts have equal capacities.
   sizes=$(tr ',' '\n' <<< "$pool" | cut -d: -f2 | sort -un)
   if [[ $sizes =~ ^[0-9]+$ ]];then
      alloc+=(--ntasks="$nn" --ntasks-per-node=1 --cpus-per-task="$sizes")
   else
      alloc+=(--ntasks="$cores")
   fi
fi
dir=jobs/$name
sha256sum -c --quiet locks/$version.sha
mkdir -m 700 "$dir"
printf '%s %s %s %s\n' "$version" "$cores" "$N" "$role" > "$dir/config"
cp "src/$version/ops/$role.sh" "$dir/command"
: > "$dir/deps"
for dep; do
  [[ "$dep" =~ ^[a-z0-9_]+$ && $(cat jobs/$dep/phase) = sealed ]]
  echo "$dep" >> "$dir/deps"
done
sha256sum "$dir/config" "$dir/command" "$dir/deps" "locks/$version.sha" > "$dir/bind"
if [[ -n "${pool:-}" ]];then
   echo "$pool" >"$dir/layout"
   sha256sum "$dir/layout" >>"$dir/bind"
   chmod 400 "$dir/layout"
fi
if [[ "$N" == 6 ]]; then sha256sum locks/allow6 >> "$dir/bind";fi
case $role in
    mcrun|edrun|compare)
       id=${name%mc}; id=${id%ed}; id=${id%cmp}
       test -s "locks/$id.plan"
       # Permit the reference solve only after the independent MC estimate is sealed.
       # The ED job itself receives no MC inputs or dependencies.
       if [[ $role = edrun ]];then
          [[ $(cat "jobs/${id}mc/phase") = sealed && -s "jobs/${id}mc/seal" ]]
       fi
       if [[ $role = mcrun ]];then [[ ! -e "jobs/${id}ed" ]];fi
       grep -Fqx "bash src/$version/ops/dispatch.sh $name $version $cores $role $N $*" "locks/$id.plan"
       sha256sum "locks/$id.plan" >>"$dir/bind";;
esac
for dep;do sha256sum "jobs/$dep/seal" >> "$dir/bind";done
chmod 400 "$dir/"{config,command,bind,deps}
sinfo -N -p normal -n example-node-384-0 -o '%N %t %C %m %f'
sbatch --parsable --hint=nomultithread "${alloc[@]}" --job-name="afdet_$name" -o "$dir/scheduler.log" "src/$version/ops/job.sbatch" "$name" |tee "$dir/id"
