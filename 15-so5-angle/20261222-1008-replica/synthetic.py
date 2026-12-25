"""Analytical and synthetic checks. No chain or reference files are read."""
from estimate import *
from paths import save
from pathlib import Path
import sys
out=Path(sys.argv[1])
rng=np.random.default_rng(6077)
# Cartesian coherent-state moments, independent of harmonic normalization
L=np.arange(4,-1,-1); x=L*(L+1)/2-6
f=np.stack([.5-x/18,1/3-x/18+(x*x+x/2-12)/(9*49)])
actual=operators()
np.testing.assert_allclose(actual[:,:8],np.column_stack([8*f[:,::2],f*[-3,1,-3,1,-3]]),atol=1.e-13)
# Independent product of 2 copies with nonuniform weights, ordered correlations.
p=8; n=4; shape=(2,n,12,3)
def fake():
    a,b=[rng.normal(size=shape)+1j*rng.normal(size=shape) for _ in range(2)]
    w=rng.uniform(.05,1,(2,n))
    M=outer(b,a)+rng.normal(size=shape+(3,))
    return dict(a=a,b=b,w=w,M=M,log=rng.normal(size=(2,n)))
X,Y=[fake() for _ in range(2)]
P=conditional(X,Y); R=conditional(Y,X)
np.testing.assert_allclose(P['R'],R['R'],atol=1.e-12)
np.testing.assert_allclose(P['r'],R['r'],atol=1.e-12)
for i in range(n):
    h,j=paired(X)[i],paired(Y)[i]
    A,B=[np.exp(z['log'][:,i].sum()) for z in (X,Y)]
    np.testing.assert_allclose((A+B)*P['R'][i],A*P['p'][i]*h+B*R['p'][i]*j,atol=1.e-12)
    np.testing.assert_allclose((A+B)*P['r'][i],A*P['p'][i]+B*R['p'][i],atol=1.e-12)
raw=[fake() for _ in range(p)]
q=pool(stack([summary(z,conditional(z,fake())) for z in raw]))
t=totals(q); a=curves(t)
for same,key in [(True,''),(False,'U')]:
    den=0; num=np.zeros((12,3,3),complex)
    for i in range(2*p):
        l=raw[i//2]; u=i%2
        for j in range(2*p):
            if i==j and not same: continue
            r=raw[j//2]; v=j%2
            for k in range(n):
                for h in range(n):
                    w=l['w'][u,k]*r['w'][v,h]
                    den+=w
                    num+=.5*w*(l['M'][u,k]+r['M'][v,h]-outer(l['b'][u,k],r['a'][v,h])-outer(r['b'][v,h],l['a'][u,k]))
    np.testing.assert_allclose(sym(num/den),a[key],atol=1.e-12)
# Exact two-pole pencil, single-pole angle, perturbations, all deletions
sets=[]
for i in range(32):
    mat=np.zeros((2,2,12,3,3),complex)
    for t in range(12):
        s=np.array([.7,.8,2.])+.002*i
        mat[:,:,t]=np.diag(np.exp(-s*t*dt)*(1+.001*i))
    d=dict(M=mat,w=np.ones((2,2)),a=np.zeros((2,2,12,3)),b=np.zeros((2,2,12,3)),log=np.zeros((2,2)))
    sets.append(summary(d,conditional(d,d)))
q=pool(stack(sets)); d,rep=fit(q)
for method,v in d.items():
    assert v['accepted'] and v['mc']['gap_se']>0
    np.testing.assert_allclose(v['gap'],d[method[0]]['gap'],atol=1.e-12)
assert abs(d['A']['gap']-.831)<.001 and abs(d['B']['gap']-.731)<.001
assert len(comparisons(q))==6
trial=curves(totals(q))['']
np.testing.assert_allclose(mkcurve(trial[:,1:,1:],d['A']['anchor'])['candidate_gap'],d['A']['gap'],atol=1.e-13)
zero=extract({'':trial*0})
assert zero['A']['candidate_gap'] is None and zero['B']['candidate_gap'] is None
save(out/'quality.json',dict(passed=True,cartesian=True,ordered=True,pair_exchange=True,conditioned=True,
     all_distinct=True,blind_fit=True,invalid_preserved=True,loo=32))
