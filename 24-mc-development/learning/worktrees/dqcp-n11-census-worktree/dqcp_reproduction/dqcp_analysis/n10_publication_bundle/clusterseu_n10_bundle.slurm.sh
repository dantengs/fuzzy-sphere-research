#!/bin/bash
#SBATCH --job-name=n10-publication-bundle
#SBATCH --partition=small
#SBATCH --cpus-per-task=1
#SBATCH --mem=512M
#SBATCH --exclude=example-node-384-4
#SBATCH --output=n10-bundle-%j.out
set -euo pipefail
: "${N10_BUNDLE_OUTPUT:?set a new output root}"
: "${N10_BUNDLE_GIT_REVISION:?set the full 40-hex builder commit}"
[ ! -e "$N10_BUNDLE_OUTPUT" ] || { echo "create-only: output exists" >&2; exit 2; }
ROOT="$(cd "$(dirname "$0")" && pwd)"
python3 "$ROOT/n10_resource_runner.py" --output "$N10_BUNDLE_OUTPUT" -- "$ROOT/n10_bundle.py" build --output "$N10_BUNDLE_OUTPUT" --builder-git-revision "$N10_BUNDLE_GIT_REVISION" "$@"
python3 "$ROOT/n10_bundle.py" validate --output "$N10_BUNDLE_OUTPUT"
python3 "$ROOT/n10_bundle.py" verify-package --output "$N10_BUNDLE_OUTPUT"
