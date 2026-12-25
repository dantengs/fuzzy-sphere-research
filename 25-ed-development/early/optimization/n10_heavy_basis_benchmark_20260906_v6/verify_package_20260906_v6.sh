#!/usr/bin/env bash
set -euo pipefail

expected=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v6
package=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
receipt=${1:-}
manifest="$package/PACKAGE_MANIFEST.sha256"
[[ "$package" == "$expected" && "$(realpath -e -- "$package")" == "$expected" ]] || exit 2
[[ -f "$manifest" && ! -L "$manifest" && -n "$receipt" && -f "$receipt" && ! -L "$receipt" ]] || exit 2
[[ "$(realpath -e -- "$receipt")" == "$receipt" ]] || exit 2
find "$package" -type l -print -quit | grep -q . && exit 2
awk 'NF != 2 || $1 !~ /^[0-9a-f]{64}$/ || $2 ~ /^\// || $2 ~ /(^|\/)\.\.($|\/)/ {exit 1}' "$manifest"
(
  cd -- "$package"
  sha256sum --strict --check PACKAGE_MANIFEST.sha256 >/dev/null
)
listed=$(mktemp)
actual=$(mktemp)
trap 'rm -f -- "$listed" "$actual"' EXIT
awk '{print $2}' "$manifest" | LC_ALL=C sort > "$listed"
(
  cd -- "$package"
  find . -type f ! -name PACKAGE_MANIFEST.sha256 -printf '%P\n' | LC_ALL=C sort
) > "$actual"
cmp -s "$listed" "$actual" || { echo "extra or missing package file" >&2; exit 2; }
manifest_sha=$(sha256sum -- "$manifest" | awk '{print $1}')
[[ "$(grep -Fxc "$manifest_sha  PACKAGE_MANIFEST.sha256" "$receipt")" == 1 ]] || exit 2
printf 'package_manifest_sha256\t%s\n' "$manifest_sha"
