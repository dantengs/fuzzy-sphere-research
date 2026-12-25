#!/bin/bash
# Build a private observer from the block2 0.5.4 archive. Never edit the installation.
set -euo pipefail
umask 077
v=/work/example/dqcp_dmrg/venv_block2
p=$v/lib/python3.9/site-packages/block2.libs
s=$1/src/core
echo "ced84b780c178d727c06c679740330b2e81d8277ec572b339e3e6f44569eadf4  $s/iterative_matrix_functions.hpp" | sha256sum -c -
test ! -e dav.so
tmp=$(mktemp -d)
trap 'rm -f "$tmp/trace_davidson.hpp" "$tmp/trace.o"; rmdir "$tmp"' EXIT
sed '1078a\                active->record(xiter, m, ck, qq, bs, sigmas, ld);' "$s/iterative_matrix_functions.hpp" > "$tmp/trace_davidson.hpp"
g++ -O3 -std=c++17 -fPIC -fvisibility=hidden -fno-gnu-unique -fopenmp -D_HAS_INTEL_MKL \
    -I"$tmp" -I"$s" -I"$v/include" -c tests/perf_dav.cpp -o "$tmp/trace.o"
g++ -shared -Wl,-z,defs -Wl,-rpath,"$v/lib:$p" "$tmp/trace.o" \
    "$p"/libgomp-*.so* "$v/lib"/libmkl_{intel_lp64,core,gnu_thread}.so.2 -o dav.so
ldd dav.so
