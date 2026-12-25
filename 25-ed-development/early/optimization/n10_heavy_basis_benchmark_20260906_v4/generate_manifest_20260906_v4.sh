#!/usr/bin/env bash
set -euo pipefail
umask 077

package=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
manifest="$package/PACKAGE_MANIFEST.sha256"
[[ "${package##*/}" == n10_heavy_basis_benchmark_20260906_v4 && ! -L "$package" && ! -e "$manifest" ]] || exit 2
find "$package" -type l -print -quit | grep -q . && exit 2
temporary=$(mktemp "${package}.manifest.XXXXXX")
trap 'rm -f -- "$temporary"' EXIT
(
  cd -- "$package"
  find . -type f ! -name PACKAGE_MANIFEST.sha256 -printf '%P\n' | LC_ALL=C sort |
    while IFS= read -r file; do sha256sum -- "$file"; done
) > "$temporary"
mv -- "$temporary" "$manifest"
trap - EXIT
