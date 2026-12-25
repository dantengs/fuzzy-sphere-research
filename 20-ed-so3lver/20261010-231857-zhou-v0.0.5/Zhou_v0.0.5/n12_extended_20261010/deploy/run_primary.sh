#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Extended_20261010/deploy/environment.sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON" "$ROOT/primary/primary_analysis.py" \
 --post "$SOURCE_ROOT/smoke/results/full_post" \
 --current "$SOURCE_ROOT/smoke/results/current_kk" \
 --audit "$SOURCE_ROOT/smoke/results/complete_independent_audit.json" \
 --extended "$ROOT/smoke/ope_N6" --require-extended \
 --N 6 --g .95 --lowN-test --output "$ROOT/smoke/primary_N6"
exec "$PYTHON" "$ROOT/deploy/physical_affinity.py" 1 \
 "$PYTHON" "$ROOT/primary/primary_analysis.py" \
 --post "$ROOT/inputs/full_post" --current "$ROOT/inputs/current_kk" \
 --audit "$ROOT/inputs/complete_independent_audit.json" \
 --extended "$ROOT/results/extended_ope" --require-extended \
 --N 12 --g 1.0092383457693275 --output "$ROOT/results/primary"
