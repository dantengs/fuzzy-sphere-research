#!/usr/bin/env bash
set -euo pipefail
dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P); receipt=
for a in "$@"; do case "$a" in --external-receipt=*) receipt=${a#*=};; *) exit 2;; esac; done
[[ "${dir##*/}" == n10_heavy_basis_benchmark_20260906_v3 && ! -L "$dir" && -n "$receipt" && -f "$receipt" && ! -L "$receipt" ]] || exit 2
for x in "$dir" "$(dirname "$dir")" "$(dirname "$(dirname "$dir")")"; do [[ ! -L "$x" ]] || { echo "ancestor symlink" >&2; exit 2; }; done
manifest="$dir/PACKAGE_MANIFEST.sha256"; [[ -f "$manifest" && ! -L "$manifest" ]] || exit 2
find "$dir" -type l -print -quit | grep -q . && { echo "package symlink" >&2; exit 2; }
awk 'NF!=2 || $2 ~ /^\/|(^|\/)\.\.($|\/)/ {exit 1}' "$manifest"
(cd "$dir" && sha256sum --strict --check PACKAGE_MANIFEST.sha256 >/dev/null)
listed=$(mktemp); actual=$(mktemp); trap 'rm -f "$listed" "$actual"' EXIT
awk '{print $2}' "$manifest" | LC_ALL=C sort > "$listed"
(cd "$dir" && find . -type f ! -name PACKAGE_MANIFEST.sha256 -printf '%P\n' | LC_ALL=C sort) > "$actual"
cmp -s "$listed" "$actual" || { echo "extra/missing package file" >&2; exit 2; }
digest=$(sha256sum -- "$manifest" | awk '{print $1}')
grep -qx "$digest  PACKAGE_MANIFEST.sha256" "$receipt" || { echo "receipt digest mismatch" >&2; exit 2; }
echo 'package=PASS'
