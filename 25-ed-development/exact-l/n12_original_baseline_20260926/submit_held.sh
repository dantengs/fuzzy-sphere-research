#!/bin/bash
# Queue the reviewed baseline without allowing it to start. Job 3021 and the
# future reviewed witness/input SHA receipt are required before release.
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouN12OriginalBaseline_20260926
CODE=$ROOT/code
SEGMENT=/nfs/work/researcher/ZhouN12Resource_20260926/checkpoints/n12_resource_preflight/segment_spaces.ckpt
test "$#" -eq 0 || { echo 'Usage: submit_held.sh' >&2; exit 64; }
test ! -e "$ROOT/reviewed_inputs.tsv" || { echo 'Reviewed receipt already exists; audit before queuing' >&2; exit 65; }
test -d "$(dirname "$SEGMENT")" || { echo 'Segment job staging missing' >&2; exit 65; }
test -n "$(squeue -h -j 3021 -o '%i')" || { echo 'Job 3021 no longer active; review checkpoint before queueing' >&2; exit 65; }
cd "$CODE"
sha256sum -c deployment.sha256
sbatch --hold --parsable --dependency=afterok:3021 n12_original_baseline.sbatch
