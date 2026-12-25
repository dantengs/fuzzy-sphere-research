#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
export TMPDIR=$root/routeA/f1/tmp
g++ -std=c++17 -O3 -Wall -Wextra -ffp-contract=off -Icore/backend \
    routeA/f1/src/fixed_driver.cpp core/backend/{io,greens,transport,quadrature,observables,spin}.cpp \
    -o routeA/f1/fixed_driver -lcrypto -lquadmath -ldl
