import json
import subprocess
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

base = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M')
roots = [base/'pilot_first', base/'pilot_remaining']
audits = [p for r in roots for p in r.glob('**/audit/*.json')]
records = [json.loads(p.read_text()) for p in audits]
ids = {r['job'] for r in records if r['exit_code'] == 0}
queue = subprocess.run(['squeue','-r','-h','-u','researcher','-o','%F %K %T'], text=True, check=True, capture_output=True).stdout.splitlines()
q = [line.split() for line in queue if line.split()[0] in ids]
running = Counter(x[2] for x in q)
finished = Counter()
latest = []
failures = []
audit_exits = Counter()
for r in roots:
    for p in r.glob('**/audit/*.log'):
        for line in p.read_text(errors='replace').splitlines():
            if line.startswith('exit='):
                audit_exits[line.split()[0]] += 1
    for p in r.glob('**/chain-*/logs/*.json'):
        data = json.loads(p.read_text())
        status = data.get('status')
        finished[status] += 1
        if status not in ('RUNNING', 'COMPLETE') or data.get('exit_code') not in (None, 0):
            failures.append({'path':str(p), 'status':status, 'exit':data.get('exit_code')})
    for p in r.glob('**/chain-*/checkpoints/latest'):
        d = p.parent / p.read_text().strip()
        m = json.loads((d/'manifest.json').read_text())
        latest.append({'path':str(p), 'sweep':m['sweep'], 'measurements':m['measurements']})
result = {'time_utc':datetime.now(timezone.utc).isoformat(), 'receipt_count':len(records),
          'unique_job_ids':len(ids), 'receipt_failures':len(records)-len(ids),
          'expected_chains':sum(len(r['chain_ids']) for r in records), 'queue_states':dict(running),
          'chain_logs':dict(finished), 'failures':failures, 'checkpoint_count':len(latest),
          'job_audit_exits':dict(audit_exits),
          'checkpoint_sweeps':dict(Counter(x['sweep'] for x in latest)),
          'checkpoint_examples':latest[:3]}
print(json.dumps(result, indent=2))
