from pathlib import Path
import json,hashlib
root=Path(__file__).resolve().parent
archive=root.parent/'mc_codex_replication'
checks=json.loads((archive/'audit/submissions.json').read_text())
for name in ('models.py','ode.py','fits.csv','points.csv','METHOD.md'):
    data=(archive/'B'/name).read_bytes()
    assert hashlib.sha256(data).hexdigest()==checks['B/'+name]
    file=root/'inputs'/name
    file.parent.mkdir(exist_ok=True)
    file.write_bytes(data)
(root/'inputs/checks.json').write_text(json.dumps({s:v for s,v in checks.items() if s in ['B/'+p.name for p in (root/'inputs').iterdir()]},indent=2))

