#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=1450G
#SBATCH --time=5-00:00:00
#SBATCH --job-name=Zhou005_N12_GTuning
#SBATCH --output=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/results/tune-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/results/tune-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006
cd "$ROOT"
sha256sum -c deployment.sha256
exec 9>"$ROOT/tuning.lock"
flock -n 9 || exit 73
source "$ROOT/deploy/environment.sh"
"$PYTHON" "$ROOT/code/verify_release_bundle.py" "$ROOT"
exec "$PYTHON" "$ROOT/code/coordinator.py" scan --N 12 --source-root "$ROOT/inputs/N12" \
 --output "$ROOT/results/N12_scan" --physics-dir "$ROOT/physics" --julia "$JULIA" --project "$ROOT/env" \
 --release-profile "$ROOT/results/release_profile.json" --rss-cap-gib 1350 --max-points 16
