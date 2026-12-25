import hashlib
import json
from pathlib import Path

here = Path(__file__).resolve().parent
base = here/'receipts'
plans = base/'pilot_remaining_batches'
checks = json.loads((plans/'sha256.json').read_text(encoding='utf8'))
assert len(checks) == 19
ids = set()
for name, expected in checks.items():
    plan = plans/name
    assert hashlib.sha256(plan.read_bytes()).hexdigest() == expected
    stem = plan.stem
    submitted = (plans/f'{stem}.submitted.txt').read_text().splitlines()
    audits = list((base/'pilot_remaining'/stem).glob('*/audit/*.json'))
    records = [json.loads(p.read_text()) for p in audits]
    assert len(submitted) == len(records) == 16
    assert all(r['exit_code'] == 0 for r in records)
    assert {r['job'] for r in records} == set(submitted)
    assert not ids.intersection(submitted)
    ids.update(submitted)
first = [json.loads(p.read_text()) for p in (base/'pilot_first').glob('*/audit/*.json')]
assert len(first) == 16 and all(r['exit_code'] == 0 for r in first)
assert not ids.intersection(r['job'] for r in first)
ids.update(r['job'] for r in first)
assert len(ids) == 320
snapshot = json.loads((base/'status_snapshot.json').read_text())
assert snapshot['receipt_count'] == snapshot['unique_job_ids'] == len(ids)
print('PASS: 19 plan hashes, 320 unique successful submission receipts, snapshot counts')
