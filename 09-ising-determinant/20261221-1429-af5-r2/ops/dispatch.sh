#!/bin/bash
# Run on ResearchCluster only. The command file is supplied by the frozen source.
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_af5_gk_20261221
name=$1; version=$2; cores=$3; role=$4; shift 4
[[ $name =~ ^[a-z0-9_]+$ && $version =~ ^[a-z0-9_]+$ && $role =~ ^[a-z0-9_]+$ ]]
dir=jobs/$name
sha256sum -c --quiet locks/$version.sha
mkdir -m 700 "$dir"
printf '%s %s\n' "$version" "$cores" > "$dir/config"
cp "src/$version/ops/$role.sh" "$dir/command"
: > "$dir/deps"
for dep; do
  [[ "$dep" =~ ^[a-z0-9_]+$ && $(cat jobs/$dep/phase) = sealed ]]
  echo "$dep" >> "$dir/deps"
done
sha256sum "$dir/config" "$dir/command" "$dir/deps" "locks/$version.sha" > "$dir/bind"
for dep;do sha256sum "jobs/$dep/seal" >> "$dir/bind";done
chmod 400 "$dir/"{config,command,bind,deps}
sinfo -N -p normal -n example-node-384-0 -o '%N %t %C %m %f'
sbatch --parsable --cpus-per-task="$cores" --job-name="af5_$name" -o "$dir/scheduler.log" "src/$version/ops/job.sbatch" "$name" |tee "$dir/id"
