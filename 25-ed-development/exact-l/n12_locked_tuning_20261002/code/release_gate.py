"""Read-only acceptance of predecessor solver tests before the N12 pilot."""
import hashlib
import json
from pathlib import Path
import sys
import tomllib

root = Path(sys.argv[1])
predecessor = Path('/nfs/work/researcher/LockedSO5Test_20261002/results')
evidence = {}
for n in (6, 10):
    path = predecessor / f'N{n}' / 'results.toml'
    raw = path.read_bytes()
    data = tomllib.loads(raw.decode())
    assert data['status'] == 'PASS', f'N{n} comparison not PASS'
    assert data['N'] == n
    assert data['repair_sha256'] == '7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad'
    cases = data['cases']
    assert len(cases) == 8 and all(c['status'] == 'PASS' for c in cases)
    evidence[f'N{n}'] = {'sha256': hashlib.sha256(raw).hexdigest(), 'cases': len(cases)}
thread_file = Path('/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/results/thread_benchmark/selected_threads.txt')
assert thread_file.read_text().strip() == '64', 'Thread-sweep selection changed'
evidence['builder_BLAS'] = 64
evidence['status'] = 'PASS'
(root / 'receipts' / 'release_gate.json').write_text(json.dumps(evidence, indent=2) + '\n')
print('RELEASE_GATE_PASS', flush=True)
