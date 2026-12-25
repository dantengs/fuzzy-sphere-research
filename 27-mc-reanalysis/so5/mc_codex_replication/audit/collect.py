"""Freeze prior outputs for later comparison. Does not read either new route."""
from pathlib import Path
from hashlib import sha256
import json
here=Path(__file__).resolve().parent
src=here.parents[1]/'mc_gemini_refit'
out=here/'reference'
sums={name:h for h,name in (s.split('  ',1) for s in (src/'SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines() if s.strip())}
checks={}
for rel in ['A/A_refit.txt','B/B_refit.txt','A/solver_status.json','B/solver_status.json','model_results.csv','matched_data.csv']:
    raw=(src/rel).read_bytes()
    assert sha256(raw).hexdigest()==sums[rel]
    dest=out/rel
    dest.parent.mkdir(exist_ok=True,parents=True)
    dest.write_bytes(raw)
    checks[rel]=sums[rel]
(out/'hashes.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf8')
print('Archived and verified', len(checks),'reference files.')

