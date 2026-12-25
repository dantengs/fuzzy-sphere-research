#!/bin/bash
# In a clean checkout on research-cluster, run from dqcp_dmrg/v0.4.0.
# The target must be a new directory under the dedicated development tree.
set -euo pipefail
umask 077
tag=${1:?supply a fresh snapshot label}
[[ $tag =~ ^[a-zA-Z0-9_.-]+$ && $tag != . && $tag != .. ]]
dest=/work/example/dqcp_dmrg/v0.4.0/p0-dev/$tag
mkdir "$dest"
src=$(pwd -P)
parent=$(dirname "$src")
test "$(basename "$src")" = v0.4.0
git -C "$parent" -c core.autocrlf=false archive --format=tar HEAD -- \
    v0.4.0/spin_dmrg v0.4.0/tests v0.4.0/scripts v0.4.0/tools/compare_scan.py v0.4.0/tools/parity_history.py \
    v0.3.0/fsdmrg v0.3.0/tests v0.3.0/configs/blind_N4.json | tar -C "$dest" -xf -
cd "$dest"
old=/work/example/dqcp_dmrg/native-spin5-01/a7/tests
cmp "$old/native_gemm.cpp" v0.3.0/tests/native_gemm.cpp
cp "$old/_native_gemm.so" v0.3.0/tests/
cd v0.4.0
find spin_dmrg tests scripts ../v0.3.0 -type f -print0 | sort -z | xargs -0 sha256sum > inputs.sha256
git -C "$parent" rev-parse HEAD > ../commit
sha256sum inputs.sha256
pwd
