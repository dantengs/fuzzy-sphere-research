#!/bin/bash
set -euo pipefail
cd '/nfs/work/researcher/O5cc_v0011_49b839ee'
tar -xzf source.tar.gz
sha256sum --check --quiet source.sha256
for f in *.sbatch; do bash -n "$f"; done
pre=$(sbatch --parsable preflight.sbatch); echo "PREFLIGHT=$pre"
n10=$(sbatch --parsable --dependency=afterok:$pre n10smoke.sbatch); echo "N10SMOKE=$n10"
