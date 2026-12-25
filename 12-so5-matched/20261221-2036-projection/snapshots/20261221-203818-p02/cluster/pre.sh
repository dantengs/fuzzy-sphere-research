#!/bin/bash
source "$1/cluster/env.sh"
pkg="$1"
work="$2"
mkdir "$work"
exec 3>&1
exec > "$work/check.log" 2>&1
trap 'echo "exit=$?" >&3' EXIT
export PYTHONPATH="$pkg:$root/core"
if [[ "$3" = compile ]]; then
    test -x "$root/solver"
    "$py" -B -m frontend.run "$root/core/configs/tiny.json" "$work/tiny" --binary "$root/solver" --blas "$blas"
    "$py" -B -m validation "$work/tiny" "$work/check.json"
    sha256sum "$root/solver" "$blas" > "$work/tools.sha256"
else
    test -r "$pkg/transfer/libdiscrete.so"
    "$py" -B "$pkg/blind/selftest.py"
    "$py" -B "$pkg/exact/lattice.py" "$work" test
fi
touch "$work/ready"
