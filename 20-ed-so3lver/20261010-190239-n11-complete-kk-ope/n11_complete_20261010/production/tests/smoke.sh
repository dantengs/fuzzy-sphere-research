#!/bin/bash
set -euo pipefail
: "${ROOT:?new deployment root required}"
: "${JULIA:?Julia path required}"
: "${FUZZIFIED_PROJECT:?accepted package project required}"
: "${LOWN_N4_SOURCE:?N4 frozen source required}"
: "${LOWN_N6_SOURCE:?N6 frozen source required}"
# Call ONLY inside the root allocation. No Slurm submission from this script.
test -n "${SLURM_JOB_ID:-}" || { echo 'compute allocation required' >&2; exit 1; }
SMOKE_ROOT=${SMOKE_ROOT:-$ROOT/production/smoke/job-$SLURM_JOB_ID}
for N in 4 6; do
    name=LOWN_N${N}_SOURCE
    "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=4 "$ROOT/production/tests/smoke.jl" "$N" "${!name}" "$SMOKE_ROOT/N$N"
done
"${PYTHON:-python3}" - "$SMOKE_ROOT" <<'PY'
import json,sys,tomllib
from pathlib import Path
p=Path(sys.argv[1]);r={str(n):tomllib.loads((p/f'N{n}/acceptance.toml').read_text()) for n in (4,6)}
assert all(v['status']=='passed' for v in r.values())
(p/'acceptance.json').write_text(json.dumps({'status':'passed','tests':r},indent=2)+'\n')
PY
