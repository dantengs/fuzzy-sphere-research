#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N11Complete_20261010/deploy/environment.sh
SOURCE_SMOKE=$ROOT/smoke/job-3259
OUTPUT=$ROOT/smoke/integration-${SLURM_JOB_ID}
mkdir -p "$OUTPUT"
"$PYTHON" - "$SOURCE_SMOKE" "$OUTPUT/actual_numeric_acceptance.json" <<'PY'
import hashlib,json,sys,tomllib
from pathlib import Path
src=Path(sys.argv[1]);result={}
for n in (4,6):
    p=src/f'N{n}/acceptance.toml'
    receipt=tomllib.loads(p.read_text())
    assert receipt['status']=='passed'
    result[str(n)]={'receipt':receipt,'receipt_sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
Path(sys.argv[2]).write_text(json.dumps({'status':'passed','source_job':3259,'tests':result},indent=2)+'\n')
PY
for N in 4 6; do
    PROFILE=$SOURCE_SMOKE/N${N}/profile.toml
    "$JULIA" --startup-file=no --threads=1 "$ROOT/audit/export_new_kk.jl" \
      "$PROFILE" "$OUTPUT/N${N}_export.json" 0:0
    "$PYTHON" "$ROOT/audit/audit_new.py" "$OUTPUT/N${N}_export.json" "$OUTPUT/N${N}_audit" \
      --profile "$PROFILE" --code "$ROOT/production/code" --smoke
    "$PYTHON" "$ROOT/ope/new_target_identity.py" --kk "$OUTPUT/N${N}_audit" \
      --output "$OUTPUT/N${N}_identity" --smoke
done
"$PYTHON" - "$OUTPUT" <<'PY'
import hashlib,json,sys
from pathlib import Path
root=Path(sys.argv[1]);receipts={}
for n in (4,6):
    for folder,name in ((f'N{n}_audit','audit.json'),(f'N{n}_identity','report.json')):
        p=root/folder/name;value=json.loads(p.read_text())
        assert value['N']==n
        receipts[f'{n}:{folder}']={'status':value['status'],'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
(root/'acceptance.json').write_text(json.dumps({'status':'passed','source_numeric_job':3259,'receipts':receipts},indent=2)+'\n')
PY
echo "N11_INDEPENDENT_INTEGRATION_COMPLETE job=$SLURM_JOB_ID UTC=$(date -u +%FT%TZ)"
