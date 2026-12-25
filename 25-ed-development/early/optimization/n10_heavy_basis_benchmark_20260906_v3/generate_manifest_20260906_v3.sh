#!/usr/bin/env bash
set -euo pipefail
dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
[[ ! -L "$dir" && ! -e "$dir/PACKAGE_MANIFEST.sha256" ]] || { echo "refuse link/overwrite" >&2; exit 2; }
find "$dir" -type l -print -quit | grep -q . && { echo "symlink forbidden" >&2; exit 2; }
(cd "$dir" && find . -type f -printf '%P\n' | LC_ALL=C sort | while IFS= read -r f; do sha256sum -- "$f"; done) > "$dir/PACKAGE_MANIFEST.sha256"
