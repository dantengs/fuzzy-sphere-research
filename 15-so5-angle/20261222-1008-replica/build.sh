#!/bin/bash
set -euo pipefail
umask 077
here=$PWD
old=/nfs/work/researcher/so5_n5_match_20261221
cd "$old"
source p03/cluster/env.sh
export PYTHONPATH="$old/core:$old/routeE:$old/p05/mc"
cd "$here"
st=build-$SLURM_JOB_ID
mkdir "$st"
sha256sum -c --quiet src.lock deps.lock
b=$old/core/backend
p=$old/scalar_pairs/v1
g++ -O3 -std=c++17 -shared -fPIC -Wall -Wextra -ffp-contract=off -I"$b" -I"$p" src/replay.cpp "$p/scalar_pairs.cpp" "$b"/{io,quadrature,greens,transport}.cpp -o "$st/replay.so" -lcrypto -lquadmath -ldl -Wl,-z,defs
sha256sum "$st/replay.so" > "$st/kernel.lock"
"$py" -B -c "import numpy, scipy, frontend.archive, moments, tasks, aggregate; print(numpy.__version__,scipy.__version__)"
echo BUILT
