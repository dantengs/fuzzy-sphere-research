#!/bin/bash
set -euo pipefail
umask 077
src=$(realpath "$1")
action="$2"
case "$action" in build|check|replay) ;; *) exit 2 ;; esac
cd "$src/../.."
source p03/cluster/env.sh
export PYTHONPATH="$root/core" LC_ALL=C
base="$root/core/backend"
input="$root/pq01/chains/0/input.bin"
plan="$root/p03/plan.json"
grep -E '  core/(backend|frontend)/|  p03/(plan.json|cluster/env.sh)$' p03.sha256 | sha256sum --quiet -c -
echo "4214c91aca0a17f01f37a71bea4361184d0b9874ef4f2def909ae27712a87f91  $input" | sha256sum -c -
echo "885732346f0e00ddb01b6cef9f0173e43717227dc1b4b31676e35d1a72312600  $plan" | sha256sum -c -
cd "$src"
sha256sum --quiet -c src.sha256
if [[ "$action" = build ]]; then
    mkdir build
    cd build
    exec > build.log 2>&1
    set -x
    date -Ins
    hostname
    /usr/bin/g++ --version
    cxx=(/usr/bin/g++ -std=c++17 -O3 -Wall -Wextra -ffp-contract=off -I"$base")
    "${cxx[@]}" -fPIC -shared "$src/layer.cpp" -o layer.so
    "${cxx[@]}" -fPIC -shared -DPQHAM_NO_SIMD "$src/layer.cpp" -o portable.so
    "${cxx[@]}" -Wl,--wrap=dqcp_v2_layer "$src/replay.cpp" "$src/layer.cpp" \
        "$base"/{greens,io,observables,sampler,spin,transport}.cpp -lcrypto -lquadmath -ldl -o replay
    sha256sum layer.so portable.so replay > build.sha256
    date -Ins
    exit 0
fi
(cd build && sha256sum -c build.sha256)
test "$SLURM_CPUS_PER_TASK" = 1
mkdir "$SLURM_JOB_ID"
cd "$SLURM_JOB_ID"
hostname
date -Ins
cat /proc/self/status | grep Cpus_allowed_list
grep -m1 '^model name' /proc/cpuinfo
grep -qw avx512f /proc/cpuinfo
sha256sum "$input" "$plan" "$blas" "$src/src.sha256"
ldd "$src/build/replay"
set -x
if [[ "$action" = check ]]; then
    "$py" -B "$src/verify.py" "$plan" "$input" "$src/build/layer.so" "$src/build/portable.so" | tee verify.json
    sha256sum verify.json > check.sha256
else
    check_dir="$src/$3"
    (cd "$check_dir" && sha256sum -c check.sha256)
    initial=$("$py" -B -c 'import json,sys;print(json.load(open(sys.argv[1]))["field_hash"])' "$check_dir/verify.json")
    "$src/build/replay" "$input" "$blas" "$initial" | tee replay.jsonl
    "$py" -B "$src/summary.py" replay.jsonl | tee summary.json
    sha256sum replay.jsonl summary.json > replay.sha256
fi
date -Ins
