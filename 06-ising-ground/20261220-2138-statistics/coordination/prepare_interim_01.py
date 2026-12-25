"""One metadata-only selection of finalized task pairs; no numerical imports."""
import hashlib
import json
import os
from pathlib import Path
from datetime import datetime, timezone

run = Path('/nfs/work/researcher/ising_ground_n5_20261220_r2')
source = run/'mc/results'
target = run/'interim-01'
target.mkdir(mode=0o700)
(target/'mc').mkdir(mode=0o700)
(target/'logs').mkdir(mode=0o700)
selected, omitted, files = [], {}, []
# Capture the list once. Later finalizations cannot enter this interim set.
present = {p.name for p in source.glob('t[0-9][0-9][0-9].json')}
for task in range(288):
    stem = f't{task:03}'
    jp, np = source/(stem+'.json'), source/(stem+'.npz')
    if jp.name not in present:
        omitted[str(task)] = 'not finalized at selection'
        continue
    try:
        meta = json.loads(jp.read_bytes())
        cell, c = divmod(task, 4)
        pair, d = divmod(cell, 2)
        p, b = divmod(pair, 4)
        expected = dict(task=task, N=5, p=p, beta=(.5,1.,2.,4.)[b],
                        dt=(.025,.0125)[d], keep=131072, warm=(512,2048)[c//2])
        if not all(meta.get(k) == v for k,v in expected.items()):
            raise ValueError('task identity mismatch')
        if meta.get('source') != 'fee053a99b2f94d134de9dda417a5c2642627e66':
            raise ValueError('source mismatch')
        if meta.get('failure') or meta.get('sweep') != expected['warm']+expected['keep']-1:
            raise ValueError('producer failed or incomplete')
        if not jp.stat().st_size or not np.stat().st_size:
            raise ValueError('empty final pair')
    except (OSError, ValueError, TypeError) as exc:
        omitted[str(task)] = str(exc) if isinstance(exc, ValueError) else type(exc).__name__
        continue
    for path in (jp, np):
        os.link(path, target/'mc'/path.name)
        h = hashlib.sha256()
        with path.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024*1024), b''):
                h.update(chunk)
        files.append(dict(task=task, name=path.name, bytes=path.stat().st_size, sha256=h.hexdigest()))
    selected.append(task)
manifest = dict(selection='final JSON, complete producer task identity, nonzero pair; no physical values inspected',
                status='INTERIM_PENDING', created_utc=datetime.now(timezone.utc).isoformat(),
                source=str(source), fixed_mc=str(target/'mc'), task_ids=selected, task_count=len(selected),
                files=files, not_selected=omitted, links='hardlinks', original_job=32845,
                comparator_sha256='4d21d76245d1323351faf2a58b919be76dfb17eadf095690dbb9a4bba0fa8839',
                note='Unselected tasks are PENDING for this interim report. The full-batch comparator FAIL is not its verdict.')
with (target/'manifest.json').open('x') as stream:
    json.dump(manifest,stream,indent=2)
    stream.write('\n')
print(json.dumps(dict(manifest=str(target/'manifest.json'), task_count=len(selected), task_ids=selected)))
