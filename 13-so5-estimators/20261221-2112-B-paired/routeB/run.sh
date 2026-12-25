#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
export PYTHONPATH="$root/core:$root/p10a/orbit:$root/p09/orbit"
stage="$1"
part="$2"
locked="$3"
out="$root/routeB/trial1"
printf '%s  routeB/lock.sha256\n' "$locked" | sha256sum --quiet -c -
sha256sum --quiet -c routeB/lock.sha256
sha256sum --quiet -c routeB/source.sha256
(cd pq01 && sha256sum --quiet -c input.lock)
case "$stage" in
    pilot) first=0; end=5 ;;
    main)
        (cd "$out" && sha256sum --quiet -c pilot.seal)
        first=5; end=64 ;;
    pool)
        (cd "$out" && sha256sum --quiet -c pilot.seal && sha256sum --quiet -c main.seal)
        /usr/bin/time -v -o "$out/pool.time" "$py" -B routeB/stats.py "$out"
        (cd "$out" && sha256sum pilot.seal main.seal pooled/* > final.seal && chmod a-w final.seal pooled/* && sha256sum final.seal)
        touch "$out/pool.complete"
        exit 0 ;;
    *) exit 2 ;;
esac
dest="$out/$stage"
pids=()
for ((i=first+part; i<end; i+=3)); do
    "$py" -B routeB/measure.py "$i" "$dest" "$blas" > "$dest/chain$i.log" 2>&1 &
    pids+=($!)
done
failed=0
for pid in "${pids[@]}"; do
    wait "$pid" || failed=1
done
test "$failed" -eq 0
{
    date -u --iso-8601=seconds
    hostname
    echo "$SLURM_JOB_ID $SLURM_CPUS_PER_TASK"
    "$py" -B -c "import sys,numpy,scipy; print(sys.version,numpy.__version__,scipy.__version__)"
    while IFS=: read -r cg controller group; do
        file="/sys/fs/cgroup$group/memory.peak"
        if [[ "$cg" == 0 && "$group" == *job* && -f "$file" ]]; then cat "$file"; fi
    done < /proc/self/cgroup
} > "$dest/part$part.status"
touch "$dest/part$part.complete"
