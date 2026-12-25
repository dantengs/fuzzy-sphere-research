#!/bin/bash
set -euo pipefail
umask 077
src=$(realpath "$1")
shift
cd "$src/../.."
source p03/cluster/env.sh
export PYTHONPATH="$root/core" LC_ALL=C
old=$root/score/fresh01/chains/0
test "$SLURM_CPUS_PER_TASK" = 1
test "$SLURMD_NODENAME" = example-node-384-0
grep -E '  core/(backend|frontend)/|  p03/cluster/env.sh$|  solver$' p03.sha256 | sha256sum --quiet -c -
echo "cd1b05c8e668e3029bb986f5b851ff4f34ea273ca0afc006aa3a927b5c14ed66  $old/input.bin" | sha256sum -c -
echo "fe65fb709553630b8c7912145aa793c3d46af8c50e2c0cda28878afc0cf129b6  $root/score/fresh01/tables.npz" | sha256sum -c -
echo "06d1367164dca94e0a521cbaafc3978a72ead32f0add6c4da9ecd2e093ea9a2b  $blas" | sha256sum -c -
cd "$src"
sha256sum -c build_inputs.sha256 bins.sha256 full.sha256
hostname
date -Ins
grep -m1 '^model name' /proc/cpuinfo
grep -qw avx512f /proc/cpuinfo
grep Cpus_allowed_list /proc/self/status
"$py" -B full_replay.py "$old" "$src/$SLURM_JOB_ID" "$blas" "$root/solver" "$@"
date -Ins
