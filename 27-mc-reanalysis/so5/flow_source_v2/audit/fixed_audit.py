"""Unchanged independent audit algorithms, pointed at the separately frozen identity fix."""
import json,hashlib,difflib
from pathlib import Path
import continuous,boundary
import numpy as np
A=Path('.')
E=Path('../evolution')
F=Path('../evolution_fixed')
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def read(f):return json.loads(f.read_bytes())
for v in read(A/'PHASE_II.lock.json')['files']:
    assert digest(A/v['file'])==v['sha256'].lower()
locks={}
for f in ['RUN.lock.json','RESULTS.lock.json']:
    v=read(F/f)
    locks[f]=dict(utc=v['UTC'],digest=digest(F/f))
    for k,h in v['hashes'].items():
        assert Path(k).name==k and digest(F/k)==h
        if k not in ['flow.py','fit.py'] and f.startswith('RUN'):
            assert digest(F/k)==digest(E/k)
diff={}
for k in ['flow.py','fit.py']:
    l,r=[(p/k).read_text(encoding='utf8').splitlines() for p in [E,F]]
    diff[k]=list(difflib.unified_diff(l,r))
    if k=='flow.py':
        r.remove('        latent[-1]=u  # t=0, exact initial value even if u is very small')
        assert r==l
    else:assert [s.replace('E1_identity_fix','E1_01') for s in r]==l
assert digest(E/'input.csv')==digest(F/'input.csv')
continuous.E=F
boundary.base=F
out=dict(locks=locks,source_diff=diff,original_manifest=digest(A/'PHASE_II.lock.json'),
         fixed=continuous.evaluate(),boundary=boundary.run())
V=out['fixed'];B=out['boundary']
t1,t2=[[json.loads(line) for line in (p/'trials.jsonl').read_bytes().splitlines()] for p in [E,F]]
def trials(v):
    return {(t['group'],t['branch'],t['start']):t for t in v}
a,b=trials(t1),trials(t2)
assert set(a)==set(b)
assert all(a[k]['initial']==b[k]['initial'] for k in a if k[-1]!='best_constrained')
out['refeed_changed']=[k for k in a if k[-1]=='best_constrained' and a[k]['initial']!=b[k]['initial']]
out['changed_validity']=[(k,a[k]['reason'],b[k]['reason']) for k in a if a[k]['reason']!=b[k]['reason']]
out['changed_termination']=[(k,a[k]['status'],b[k]['status']) for k in a if a[k]['status']!=b[k]['status']]
orig=read(A/'RECHECK.json')['evolution']
out['group_counts']={k:{h:len(v) for h,v in row.items()} for k,row in V['competition'].items()}
out['competition_identical']=orig['competition']==V['competition']
ro,rf=[{g['group']:g for g in read(p/'results.json')} for p in [E,F]]
out['general_chi_differences']={k:abs(g['fits']['general']['chi']-rf[k]['fits']['general']['chi']) for k,g in ro.items()}
out['new_branches']=[]
out['large_changes']=[]
for k,g in ro.items():
    for name,v in g['fits'].items():
        n=rf[k]['fits'][name]
        if not v and n:
            out['new_branches'].append([k,name,n['delta'],n['edges'],n['p']])
        elif v and not n:out['large_changes'].append([k,name,v['delta'],None])
        elif v and n and abs(v['chi']-n['chi'])>1e-5*(1+v['chi']):
            out['large_changes'].append([k,name,v['delta'],n['delta']])
out['max_general_loss_change']=max(out['general_chi_differences'].values())
Path('FIXED_RECHECK.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.tolist())+'\n',encoding='utf8')
print({k:v for k,v in out.items() if k in ('group_counts','competition_identical','new_branches','large_changes','max_general_loss_change')})
print('changed',len(out['changed_validity']),len(out['changed_termination']),len(out['refeed_changed']))
print(V['counts'],V['max_scaled_diff'],V['nonterminated'])
print({k:v for k,v in B.items() if k!='changed'})

