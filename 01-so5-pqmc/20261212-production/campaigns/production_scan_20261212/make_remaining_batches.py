"""Split the original registered pilot after removing the first submitted batch."""
import hashlib
import json
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parent / 'production_pilot_20261212_proposal'
full = json.loads((root / 'plan.json').read_text(encoding='utf8'))['points']
first = json.loads((here / 'pilot_first_batch.json').read_text(encoding='utf8'))['points']
assert len(full) == 320 and len(first) == 16
assert all(p in full for p in first)
remaining = [p for p in full if p not in first]
assert len(remaining) == 304
assert len({p['config'] for p in remaining}) == 304
assert all(p['chains'] == list(range(16)) for p in remaining)
out = here / 'pilot_remaining_batches'
out.mkdir(exist_ok=False)
manifest = {}
for start in range(0, len(remaining), 16):
    path = out / f'batch_{start // 16 + 1:02d}.json'
    path.write_text(json.dumps({'points': remaining[start:start + 16]}, indent=2) + '\n', encoding='utf8')
    manifest[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
(out / 'sha256.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf8')
print(len(manifest), len(remaining), 16 * len(remaining))
