#!/bin/bash
set -euo pipefail
# Read allocated nodes of the protected projects, never execute a job name.
squeue -h --states=RUNNING,COMPLETING,CONFIGURING,SUSPENDED -o '%j|%N' |
while IFS='|' read -r name nodes; do
    case "$name" in
        *SO5G44*|*SimBootJob*)
            test -n "$nodes" || { echo 'Cannot resolve protected-project nodes' >&2; exit 1; }
            scontrol show hostnames "$nodes"
            ;;
    esac
done | sort -u
