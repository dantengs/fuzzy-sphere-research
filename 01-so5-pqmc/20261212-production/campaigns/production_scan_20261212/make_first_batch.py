"""Extract the preregistered N=8,12, g=1.0 pilot configurations."""
import json
import re
from pathlib import Path

root = Path(__file__).resolve().parent.parent / 'production_pilot_20261212_proposal'
plan = json.loads((root / 'plan.json').read_text(encoding='utf8'))
selected = [p for p in plan['points'] if re.fullmatch(
    r'pilot_N(?:8|12)_g1p0_.*\.json', p['config'])]
assert len(selected) == 16
assert all(p['chains'] == list(range(16)) for p in selected)
out = Path(__file__).resolve().parent / 'pilot_first_batch.json'
with out.open('x', encoding='utf8') as f:
    json.dump({'points': selected}, f, indent=2)
    f.write('\n')
print(out, len(selected), sum(len(p['chains']) for p in selected))
