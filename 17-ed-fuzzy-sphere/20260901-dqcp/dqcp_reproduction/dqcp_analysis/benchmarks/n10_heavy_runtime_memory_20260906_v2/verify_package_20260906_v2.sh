#!/usr/bin/env bash
# Verify an unchanged deployed v2 package from its relative-path SHA-256 manifest.
set -euo pipefail
umask 077

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
[[ "${script_dir##*/}" == n10_heavy_runtime_memory_20260906_v2 ]] || {
  echo "invalid v2 package directory: $script_dir" >&2; exit 2;
}
[[ ! -L "$script_dir" ]] || { echo "package directory must not be a symlink" >&2; exit 2; }
manifest="$script_dir/PACKAGE_MANIFEST.sha256"
[[ -f "$manifest" && ! -L "$manifest" ]] || { echo "missing package manifest" >&2; exit 2; }
(
  cd -- "$script_dir"
  sha256sum -c --status "$(basename -- "$manifest")"
)
printf 'dqcp-n10-heavy-runtime-memory-benchmark/20260906-v2 package verification: PASS\n'
