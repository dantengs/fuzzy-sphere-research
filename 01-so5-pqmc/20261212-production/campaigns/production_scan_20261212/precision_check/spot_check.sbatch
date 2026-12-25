#!/bin/bash
#SBATCH --job-name=dqcp_n24_mp
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --signal=B:USR1@300
set -euo pipefail
# Args: source release blas reference manifest manifest_sha campaign_sha output python spot_build spot_build_sha
source_dir=$1
release=$2
blas=$3
reference=$4
manifest=$5
bundle_sha=$6
campaign_sha=$7
output=$8
python=$9
spot_build=${10}
spot_build_sha=${11}
: "${SLURM_JOB_ID:?must run under Slurm}"
export PYTHONPATH="$release/src" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# $output is exclusively created by spot_check.py; shell log is a separate sibling.
joblog="${output}.slurm-${SLURM_JOB_ID}.log"
child=
finish() { rc=$?; printf 'exit=%s utc=%s job=%s\n' "$rc" "$(date -u -Is)" "$SLURM_JOB_ID" >> "$joblog"; }
shutdown() { if [[ -n "$child" ]]; then kill -TERM "$child" 2>/dev/null || true; fi; }
trap finish EXIT
trap shutdown USR1 TERM
printf 'start=%s host=%s job=%s\n' "$(date -u -Is)" "$(hostname)" "$SLURM_JOB_ID" > "$joblog"
timeout --signal=TERM --kill-after=120s 46h "$python" -B "$(dirname "$manifest")/spot_check.py" \
    --source "$source_dir" --release "$release" --blas "$blas" --reference "$reference" \
    --manifest "$manifest" --bundle-sha256 "$bundle_sha" --campaign-sha256 "$campaign_sha" \
    --spot-build "$spot_build" --spot-build-sha256 "$spot_build_sha" \
    --pair 0 --pair 140 --budget-seconds 162000 --out "$output" &
child=$!
wait "$child"
