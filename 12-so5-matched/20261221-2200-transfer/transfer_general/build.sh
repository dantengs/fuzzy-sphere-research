#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
run=$root/transfer_general/e1
sha256sum --quiet -c "$run/build_inputs.sha256"
export TMPDIR=$run/tmp
cd "$run/src"
g++ --version
test ! -e libtg.so
make libtg.so
sha256sum libtg.so > ../build.lock
chmod a-w libtg.so ../build.lock
