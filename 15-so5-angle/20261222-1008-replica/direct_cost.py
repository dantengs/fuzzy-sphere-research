"""Standalone timing of the direct two-copy reduction on the same shared paths. No swapped data."""
import sys
from pathlib import Path
from paths import read,save,verify,require
from estimate import *
out=Path(sys.argv[1]); pred=read('lock1/predictions.json')
F=basis(pred['c']); scores=[]
for i in range(32):
    with np.load(f'paths{i%5}/p{i:02}/paths.npz') as r: x=transform(r,F)
    w=x['w']; p=w.prod(axis=0)
    a=dict(w=w.sum(axis=1),a=np.einsum('ct,ctij->cij',w,x['a']),
           b=np.einsum('ct,ctij->cij',w,x['b']),M=np.einsum('ct,ctijk->cijk',w,x['M']),
           p=p.sum(),P=np.einsum('t,tijk->ijk',p,paired(x)))
    scores.append(a)
q=stack(scores)
def measure(skip):
    r={k:v.sum(0)-(v[skip] if skip>=0 else 0) for k,v in q.items()}
    w=r['w'].sum()
    c=sym(r['M'].sum(0)/w-outer(r['b'].sum(0)/w,r['a'].sum(0)/w))
    return extract({'':c,'P':sym(r['P']/r['p'])})
d=measure(-1)
reps=[measure(i) for i in range(32)]
for key in ('AP','BP'):
    E._finish_s(d[key],[r[key] for r in reps])
    check=pred['methods'][key]
    verify(check['candidate_gap'],d[key]['candidate_gap'],'central')
    verify(check['mc']['gap_se'],d[key]['mc']['gap_se'],'uncertainty')
    require(check['reasons']==d[key]['reasons'],'acceptance mismatch')
save(out/'quality.json',dict(reproduced=['AP','BP'],passed=True))
