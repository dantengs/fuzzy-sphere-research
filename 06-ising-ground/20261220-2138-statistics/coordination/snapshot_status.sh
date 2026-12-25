#!/bin/bash
# One metadata-only observation. Never opens scientific files or job streams.
set -uo pipefail
umask 077
JOB=32845
RUN=/nfs/work/researcher/ising_ground_n5_20261220_r2
STAMP=$(date -u +%Y%m%dT%H%M%S.%NZ)
SNAP="$RUN/status/$STAMP"
mkdir -p "$RUN/status"
mkdir "$SNAP" || exit 1
date -u +%Y-%m-%dT%H:%M:%SZ > "$SNAP/observed-at.txt"
squeue -r -h -j "$JOB" -o '%i|%T|%N|%M|%l|%C|%m|%R' > "$SNAP/squeue.txt" 2> "$SNAP/squeue.stderr"
printf '%s\n' "$?" > "$SNAP/squeue.exit"
scontrol -dd show job "$JOB" > "$SNAP/scontrol.txt" 2> "$SNAP/scontrol.stderr"
printf '%s\n' "$?" > "$SNAP/scontrol.exit"
for area in mc/results mc/logs ed/results; do
    tag=${area//\//_}
    { find "$RUN/$area" -maxdepth 1 -type f -printf '%p\t%s\n' | sort; } > "$SNAP/$tag.files.tsv" 2> "$SNAP/$tag.stderr"
    printf '%s\n' "$?" > "$SNAP/$tag.exit"
    awk -F '\t' '{n++; bytes+=$2} END {printf "files=%d bytes=%.0f\n",n,bytes}' "$SNAP/$tag.files.tsv" > "$SNAP/$tag.summary"
done
awk -F '|' '{n[$2]++} END {for (state in n) print state,n[state]}' "$SNAP/squeue.txt" | sort > "$SNAP/states.txt"
awk -F '|' '{n[$3]++} END {for (node in n) print node,n[node]}' "$SNAP/squeue.txt" | sort > "$SNAP/nodes.txt"
printf 'snapshot=%s\n' "$SNAP"
cat "$SNAP/states.txt" "$SNAP/nodes.txt" "$SNAP/mc_results.summary" "$SNAP/mc_logs.summary" "$SNAP/ed_results.summary"
