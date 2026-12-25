#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N11CPUOpt_20261010/deploy/environment.sh
OUT=$1
N=$2
PROFILE=$OUT/candidate_N$N/profile.toml
pairs=0:0
[[ $N == 6 ]] && pairs=0:0,0:1
"$JULIA" --startup-file=no --threads=1 "$ROOT/audit/export_new_kk.jl" "$PROFILE" "$OUT/N${N}_opt_export.json" "$pairs"
"$PYTHON" "$ROOT/audit/audit_new.py" "$OUT/N${N}_opt_export.json" "$OUT/N${N}_opt_audit" --profile "$PROFILE" --code "$ROOT/production/code" --smoke
"$PYTHON" "$ROOT/ope/new_target_identity.py" --kk "$OUT/N${N}_opt_audit" --output "$OUT/N${N}_opt_identity" --smoke
