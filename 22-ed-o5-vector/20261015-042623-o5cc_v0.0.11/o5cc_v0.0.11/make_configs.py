"""o5cc_v0.0.11 test helper: write the nine o5_v0.0.7 channel configs for one N and coupling points,
exactly as o5_v0.0.7/fit_driver.py would (same keys), so both workers can be run on identical input.
usage: python make_configs.py N OUTDIR [threads] [U1,h1 ...]"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'o5_v0.0.7'))
from objective import CHANNELS, key

n = int(sys.argv[1]); out = Path(sys.argv[2]); threads = int(sys.argv[3]) if len(sys.argv) > 3 else 16
points = [tuple(map(float, a.split(','))) for a in sys.argv[4:]] or [(0.197, -0.0985)]
dims = json.loads((HERE / 'dimensions.json').read_text())['dimensions'][str(n)]
out.mkdir(parents=True, exist_ok=True)
for name, L, q1, q2, p, c2, count in CHANNELS:
    cfg = {'n': n, 'L': L, 'q1': q1, 'q2': q2, 'p': p, 'c2': c2, 'count': count, 'threads': threads, 'workers': threads,
           'native_threads': threads, 'dense_limit': 2500, 'assembly_guard_gib': 48.0, 'expected_dimension': dims[name],
           'points': [{'id': key(v), 'U1': v[0], 'h1': v[1]} for v in points]}
    lines = [f'{k} = ' + (json.dumps(v) if isinstance(v, str) else str(v).lower()) for k, v in cfg.items() if k != 'points']
    for pt in cfg['points']:
        lines.append('\n[[points]]'); lines += [f'{k} = ' + (json.dumps(v) if isinstance(v, str) else repr(v)) for k, v in pt.items()]
    (out / f'{name}.toml').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
print(' '.join(c[0] for c in CHANNELS))
