#!/bin/bash
set -euo pipefail
set -o noclobber
base=/nfs/work/researcher/dqcp_pilot_20261212.vARv0M
py=/nfs/work/researcher/venv_dqcp_v2/bin/python
blas=/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so
cd "$base/dqcp_standalone"
"$py" -B - "$base" <<'PY'
import hashlib, json, pathlib, sys
base = pathlib.Path(sys.argv[1])
plans = base/'pilot_remaining_batches'
checks = json.loads((plans/'sha256.json').read_text())
assert len(checks) == 19
for name, checksum in checks.items():
    assert hashlib.sha256((plans/name).read_bytes()).hexdigest() == checksum
original = json.loads((base/'campaigns/production_pilot_20261212_proposal/plan.json').read_text())['points']
first = json.loads((base/'pilot_first_batch.json').read_text())['points']
rest = [point for name in sorted(checks) for point in json.loads((plans/name).read_text())['points']]
assert len(first) == 16 and len(rest) == 304
assert len({p['config'] for p in first+rest}) == 320
assert {p['config']:p for p in first+rest} == {p['config']:p for p in original}
assert all(p['chains'] == list(range(16)) for p in first+rest)
print('REGISTERED_PLAN_AND_HASHES_VERIFIED', flush=True)
PY
for plan in "$base"/pilot_remaining_batches/batch_*.json; do
    batch=${plan##*/}; batch=${batch%.json}
    out="$base/pilot_remaining/$batch"
    "$py" -B -m frontend.campaign "$base/release" "$blas" "$out" "$plan" --node epyc7j13-256-2 > "$base/pilot_remaining_batches/${batch}.preflight.json"
    "$py" -B -m frontend.campaign "$base/release" "$blas" "$out" "$plan" --node epyc7j13-256-2 --submit > "$base/pilot_remaining_batches/${batch}.submitted.txt"
    "$py" -B - "$out" "$base/pilot_remaining_batches/${batch}.submitted.txt" <<'PY'
import json, pathlib, sys
out, receipt = map(pathlib.Path, sys.argv[1:])
ids = receipt.read_text().splitlines()
audits = list(out.glob('*/audit/*.json'))
assert len(ids) == 16 and len(set(ids)) == 16 and all(x.isdigit() for x in ids)
assert len(audits) == 16
records = [json.loads(x.read_text()) for x in audits]
assert all(r['exit_code'] == 0 for r in records)
assert {r['job'] for r in records} == set(ids)
print(out.name, 'VERIFIED', ','.join(ids), flush=True)
PY
done
