#!/bin/bash
set -euo pipefail
P=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
blocked=$(bash "$P/list_blocked_nodes.sh")
node=${SLURMD_NODENAME:-$(hostname -s)}
if printf '%s\n' "$blocked" | grep -Fxq -- "$node"; then
    echo "FAIL_PROTECTED_PROJECT_ON_NODE $node" >&2
    exit 1
fi
echo "NODE_GUARD_PASS $node"
