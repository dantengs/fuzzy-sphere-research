#!/bin/bash
set -euo pipefail
umask 077
here=$PWD
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
export PYTHONPATH="$root/core:$root/p05/mc:$root/routeE" LC_ALL=C BLAS_FILE="$blas" LIB_FILE="$here/build-43347/replay.so"
cd "$here"
[[ "$SLURMD_NODENAME" == example-node-384-* ]]
lock=$1; shift
sha256sum --quiet -c deps.lock src.lock build-43347/kernel.lock "$lock"
dir=$1; mode=$2; shift 2
mkdir -m700 "$dir"
date -u +"%FT%TZ" > "$dir/start"
timed() { "$py" -B "$root/score/rss.py" "$dir/timing" "$py" -B "$@" >"$dir/internal.out" 2>"$dir/internal.err"; }
case "$mode" in
  pilot|train|prepare) timed src/paths.py "$mode" "$dir";;
  sample) timed "$root"/p05/mc/tasks.py run "$1" "$root/pqham/v04/build/combined" "$blas" "$2" 5;;
  paths|swap) timed src/paths.py "$mode" "$dir" "$1" "$2";;
  *) timed src/"$mode".py "$dir" "$@";;
esac
sha256sum -c --quiet "$lock"
find "$dir" -type f -print0 | sort -z | xargs -0 sha256sum > "$dir.seal"
echo "complete $mode $dir"
