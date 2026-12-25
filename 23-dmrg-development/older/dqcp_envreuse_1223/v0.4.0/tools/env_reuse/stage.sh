#!/bin/bash
# Run in a fresh experiment directory under v0.4.0/envreuse-1223, containing
# a git archive (src.tar) extracted from dqcp_dmrg/. Refuse to overwrite.
set -euo pipefail
umask 077
mkdir logs
v4=v0.4.0
v3=v0.3.0
p=../../perf04-01
old=../../p0-dev/a11/v0.4.0
cmp "$v4/tools/env_batch/project.cpp" "$p/env/s1/project.cpp"
cmp "$v4/tools/env_batch/benchmark.py" "$p/env/s1/benchmark.py"
cmp "$v3/tests/native_gemm.cpp" ../../../native-spin5-01/a7/tests/native_gemm.cpp
cp "$p/env/s1/project.so" "$v4/tools/env_batch"
cp ../../../native-spin5-01/a7/tests/_native_gemm.so "$v3/tests"
sha256sum -c - <<'END'
187ad7c6756da45c3932c7ce011dc48d8b22fb8cc81c11b4e809c6c6f1f101ce  v0.4.0/tools/env_batch/project.so
1bf716fef95b00a0453f46f410f75913bb629808592056b0ac3da6b8933cd434  v0.3.0/tests/_native_gemm.so
END
if [[ $# -gt 0 ]]; then
    case $1 in
        6) job=44042; initial=6; final=8 ;;
        10) job=44048; initial=4; final=6 ;;
        *) exit 2 ;;
    esac
    cp "$p/v4/verify_native/join.so" "$v4/tools/verify_native/"
    echo '8a18ba557227c33f2a013e1c26f148e9d7d8c272d4492dfe5f8d8f2f3c453fb8  v0.4.0/tools/verify_native/join.so'|sha256sum -c -
    parent="$v4/results_cluster/p0/a11/v0.4.0"
    dest=public/k$1
    mkdir -p "$dest/checkpoints"
    cp "$parent/inputs.sha256" public/
    cp "$parent/k$1/config.json" "$parent/k$1/verified-$job.json" "$dest/"
    for gen in "$initial" "$final"; do
        src=k$1/checkpoints/generation_0000000$gen
        for f in manifest.json COMPLETE; do
            cmp "$old/$src/$f" "$parent/$src/$f"
        done
        mkdir "public/$src"
        cp "$parent/$src/"{COMPLETE,manifest.json} "public/$src"
        if [[ $gen -eq $initial ]]; then
            cp "$old/$src/state.npz" "public/$src/"
        fi
    done
    chmod -R a-w public
    find public -type f -print0|sort -z|xargs -0 sha256sum > public.sha256
    sha256sum public.sha256
fi
git get-tar-commit-id < src.tar > commit
find v0.* -type f -print0|sort -z|xargs -0 sha256sum > inputs.sha256
sha256sum commit src.tar inputs.sha256
cat commit
scontrol show node epyc7j13-256-0|grep -E 'CPUAlloc|RealMemory|State'
