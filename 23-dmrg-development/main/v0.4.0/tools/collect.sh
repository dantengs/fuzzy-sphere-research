#!/bin/bash
# Build a fresh portable archive of P0 logs. No state vectors or whole worktrees.
# Run after the submitted jobs finish, from .../v0.4.0/p0-dev on research-cluster.
set -euo pipefail
umask 077
[[ $PWD == /work/example/dqcp_dmrg/v0.4.0/p0-dev ]]
out=$(mktemp -d "$PWD"/public-report.XXXXXXXX)
find a{8,9,10,11}/v0.4.0 -type f \( -name 'job-*.out' -o -name 'inputs.sha256' \
    -o -name 'config.json' -o -name 'verified-*.json' -o -name 'manifest.json' \
    -o -name 'COMPLETE' -o -name 'compare_scan.py' -o -name 'parity_history.py' \) -print0 | LC_ALL=C sort -z > "$out/list"
# Keep the original digest of each solver snapshot even when local checkout
# line endings differ. The submitted tarballs remain in the simulation tree.
sha256sum a{8,9,10,11}/src.tgz > "$out/sources.sha256"
xargs -0 sha256sum < "$out/list" > "$out/SHA256SUMS"
tar -czf "$out/records.tar.gz" --null -T "$out/list" -C "$out" SHA256SUMS sources.sha256
sha256sum "$out/records.tar.gz"
