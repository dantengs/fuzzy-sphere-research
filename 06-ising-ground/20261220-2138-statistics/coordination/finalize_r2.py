"""One final metadata/file-hash inventory after array 32845 has no active tasks."""
import hashlib
import json
from pathlib import Path
import subprocess
from datetime import datetime, timezone

run = Path('/nfs/work/researcher/ising_ground_n5_20261220_r2')
source = run/'mc/results'
active = subprocess.check_output(['squeue','-r','-h','-j','32845','-o','%i %T'], text=True)
if active.strip():
    raise SystemExit('Array still has active scheduler records; no final inventory written')
files, complete, failures, identities = [], [], [], []
for task in range(288):
    jp, np = (source/f't{task:03}.{ext}' for ext in ('json','npz'))
    if not jp.is_file() or not np.is_file() or not jp.stat().st_size or not np.stat().st_size:
        raise SystemExit(f'Final pair missing or empty: task {task}')
    meta = json.loads(jp.read_bytes())
    cell, c = divmod(task, 4)
    pair, d = divmod(cell, 2)
    p, b = divmod(pair, 4)
    expected = dict(task=task, N=5, p=p, beta=(.5,1.,2.,4.)[b], dt=(.025,.0125)[d],
                    warm=(512,2048)[c//2], keep=131072)
    valid = all(meta.get(k) == v for k,v in expected.items()) and meta.get('source') == 'fee053a99b2f94d134de9dda417a5c2642627e66'
    if not valid:
        identities.append(task)
    if meta.get('failure'):
        failures.append(task)
    if valid and not meta.get('failure') and meta.get('sweep') == expected['warm']+expected['keep']-1:
        complete.append(task)
    for path in (jp,np):
        before = path.stat()
        h = hashlib.sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024*1024), b''):
                h.update(chunk)
        after = path.stat()
        if (before.st_size,before.st_mtime_ns) != (after.st_size,after.st_mtime_ns):
            raise SystemExit(f'File changed during inventory: {path.name}')
        files.append(dict(task=task,name=path.name,bytes=after.st_size,sha256=h.hexdigest()))
manifest = dict(status='FULL_BATCH_FINALIZED', created_utc=datetime.now(timezone.utc).isoformat(),
    source=str(source), task_ids=list(range(288)), task_count=288, file_count=len(files), files=files,
    producer_complete_count=len(complete), producer_complete_task_ids=complete,
    recorded_failure_task_ids=failures, identity_issue_task_ids=identities,
    original_job=32845, active_scheduler_records_at_inventory=0,
    scheduler_snapshot=str(run/'status/20261220T154341.176839342Z'),
    note='Final JSON is written after the NPZ. No raw scalar values were inspected; no raw samples copied. '
         'Missing historical Slurm terminal records are not inferred from this producer inventory.')
with (run/'final-manifest.json').open('x') as out:
    json.dump(manifest,out,indent=2)
    out.write('\n')
print(json.dumps(dict(manifest=str(run/'final-manifest.json'),task_count=288,file_count=len(files),
    producer_complete_count=len(complete),recorded_failures=len(failures),identity_issues=len(identities))))
