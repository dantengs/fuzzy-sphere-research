"""Read the frozen, sealed pass flags. No scientific recomputation or data output."""
import hashlib, json, sys
from pathlib import Path

run=sys.argv[1]
def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def load(path):
    return json.loads(Path(path).read_bytes())
def check(ok):
    if not ok: raise RuntimeError("qualification not established")
cmp=Path('jobs')/(run+'cmp')/'run'/'comparison.json'
data=load(cmp)
check(data['point']==dict(N=5,Ne=5,h=3.16,V0=9.5,V1=2.0))
check(data['blocks']==64 and data['paths']==32768 and data['primary_beta']==0.4)
check(data['rules']['tests']==18 and data['rules']['relative_goal']==0.01)
check([t['beta'] for t in data['rows']]==[0.2,0.4])
check(data['n_finite_failed']==0 and not data['primary_failed_budgets'])
for flag in ('valid_mc','valid_ed','finite_gate_pass','primary_pass','energies_pass'):
    check(data[flag] is True)
for part,filename,key in [('mc','estimate.json','estimate_sha256'),('ed','ref/reference.json','reference_sha256')]:
    check(digest('jobs/'+run+part+'/run/'+filename)==data[key])
with open('locks/allow6','x') as f:
    for file in ['locks/'+run+'.plan']+['jobs/'+run+role+'/seal' for role in ('mc','ed','cmp')]+[str(cmp)]:
        print(digest(file),file,sep="  ",file=f)
