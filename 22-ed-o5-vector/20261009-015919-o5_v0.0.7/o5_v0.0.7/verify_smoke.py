import json
from pathlib import Path
import sys
p=Path(sys.argv[1])
r=json.loads((p/'fit_summary.json').read_text())
assert r['N']==6 and r['evaluated_points']==1
s=r['selected']
assert s['U1']==.197 and s['h1']==-.0985 and len(s['proofs'])==9
assert abs(s['objective']['Q_protected']-.06340920780573006)<1e-9
assert abs(s['objective']['cost_full_target_informed']-.06688507850479228)<1e-9
stats=list(p.rglob('*.resources.json'))
assert len(stats)==9
assert all(json.loads(q.read_text())['status']=='complete' for q in stats)
print('PREFLIGHT_ACCEPTED: N6 nine channels, independent historic objective, Linux telemetry')
