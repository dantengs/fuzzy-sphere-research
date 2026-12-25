"""Post-unblinding diagnostics only. No new sample, estimator selection or adjustment."""
from pathlib import Path
import sys
from paths import read,save,require,verify
from estimate import *
out=Path(sys.argv[1])
pred=read('lock1/predictions.json')
F=basis(pred['c']); d=pred['methods']
V=np.array([[0,*d['A']['anchor']['direction']],[1,0,0]])
W=V@F
Z=[]
def get(i,kind):
    with np.load(f'{kind}{i%5}/p{i:02}/{kind}.npz') as f:
        return transform(f,W)
def m(x):
    return np.stack([np.tensordot(x[...,i:i+4],wt,axes=([-1],[0])) for i in (0,2)],-1)
# Scalars, not absolute squares. The late endpoint already carries its adjoint.
def reduced(x):
    return np.diagonal(x,axis1=-2,axis2=-1).real.swapaxes(-1,-2)
for i in range(32):
    x=get(i,'paths'); y=get(i,'swap'); s=conditional(x,y)
    Z.append(dict(w=x['w'],a=x['a'].swapaxes(-1,-2),b=x['b'].swapaxes(-1,-2),
                  M=reduced(x['M']),P=reduced(s['P']),R=reduced(s['R']),p=s['p'],r=s['r'],mix=s['mix']))
z=stack(Z); w=z['w'][...,None,None]
a=(z['a']*w).sum((0,1,2))/w.sum(); b=(z['b']*w).sum((0,1,2))/w.sum()
Y=m(z['M']-(z['a']*b+z['b']*a-a*b).real)
mu=(w*Y).sum((0,1,2))/w.sum()
score={'':((w*(Y-mu)).sum(1),mu)}
for k in 'PR':
    ww=z[k.lower()][...,None,None]
    Y=m(z[k]);mu=Y.sum((0,1))/ww.sum()
    score[k]=(Y-ww*mu,mu)
def concentration(v):
    a=(v-v.mean())**2
    j=np.unravel_index(np.argmax(a),a.shape)
    row=v.sum(1); u=(row-row.mean())**2
    return dict(pair_share=float(u.max()/u.sum()),measurement_share=float(a.max()/a.sum()),
           max_pair=int(np.argmax(u)),max_pair_measurement=[int(k) for k in j],
           swap_probability_at_max=float(z['mix'][j]),pair_effective=1./float(np.sum((u/u.sum())**2)))
report={}
for k,(t,mu) in score.items():
    for j,label in enumerate('AB'):
        name=label+k
        verify(mu[j],np.asarray(d[name]['projected_main'])[[0,2]],'moment cross-check')
        gap=np.array(d[name]['deletion_gap'])
        jack=(gap-gap.mean())**2
        report[name]=dict(M2=concentration(t[:,:,j,1]),linear_gap=concentration(
            t[:,:,j,0]/mu[j,0]-t[:,:,j,1]/mu[j,1]),jack_gap_max=float(jack.max()/jack.sum()),
            gap_range=[float(gap.min()),float(gap.max())])
save(out/'tails.json',report)
