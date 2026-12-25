#!/bin/bash
set -euo pipefail
mkdir -p '/nfs/work/researcher/O5cc_v007_4a105afd/results'
cd '/nfs/work/researcher/O5cc_v007_4a105afd'
tar -xzf source.tar.gz
sha256sum --check --quiet source.sha256
for f in *.sbatch; do bash -n "$f"; done
pre=$(sbatch --parsable smoke.sbatch); echo "SMOKE=$pre"
for k in L2n L3n L3v; do id=$(sbatch --parsable --dependency=afterok:$pre $k.sbatch); echo "$k=$id"; done
