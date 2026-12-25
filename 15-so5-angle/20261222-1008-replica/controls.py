"""Second, independent identities for the synthetic blind gate."""
from estimate import *
from pathlib import Path
from paths import save,archive,old,read
import sys
out=Path(sys.argv[1])
def equal(a,b):
    np.testing.assert_allclose(a,b,atol=2e-11,rtol=2e-11)
# Integral of [1-n.n']/2 and its square in tensor product, with fixed coherent-state frame.
from frontend import config
cfg=read('sample1/plan.json')['mc']
tab=config.static_tables(cfg)
u=tab['u_hat']; rho=tab['rho']
A=u[:,:,None]*u[:,None,:].conj()
cos=2*abs(u@u.conj().T)**.5-1
dist=(1-np.clip(cos,-1.,1.))/2
# Build two orbital operators from the Cartesian L_i independent of angular quadrature.
Lp=np.diag(np.sqrt([4.,6.,6.,4.]),-1)
LL=[(Lp+Lp.T)/2,(Lp-Lp.T)/(2j),np.diag(np.arange(-2,3))]
L2=12*np.eye(25)+2*sum(np.kron(L,L) for L in LL)
val,V=np.linalg.eigh(L2)
even=operators()
for p in [1,2]:
    w=5*rho**2/9
    X=np.einsum('qab,qk,kcd->acbd',A,dist**p*np.outer(w,w),A,optimize=True).reshape(25,25)
    B=V.conj().T@X@V
    f=even[p-1,3:8]/[-3,1,-3,1,-3]
    L=np.rint((np.sqrt(1+4*val)-1)/2).astype(int)
    equal(B,np.diag(f[4-L]))
    equal(even[p-1,:3],8*f[::2])
    equal(even[p-1,8],50*np.trace(X.reshape(5,5,5,5).swapaxes(2,3).reshape(25,25))/5)
# Constant shift of either endpoint leaves connected response invariant even at unequal VEV.
rng=np.random.default_rng(2701)
series0=rng.normal(size=(32,2,7,12,3))+1j*rng.normal(size=(32,2,7,12,3))
w=rng.uniform(.1,1,(32,2,7)); q0=None
for shift in [0.,-38.2]:
    vals=[]
    for k,s in enumerate(series0):
        b=s.conj()*1.2+shift; a=s+shift
        data=dict(M=outer(b,a)+np.eye(3),a=a,b=b,w=w[k],log=np.zeros((2,7)))
        vals.append(summary(data,conditional(data,data)))
    q=curves(totals(pool(stack(vals))))
    if q0 is None: q0=q
    else:
        for j in q0:equal(q[j],q0[j])
for n in (31,32,64):
    x=rng.normal(size=(n,4)); equal(se(x),np.std(x,axis=0,ddof=1)*(n-1)/np.sqrt(n))
streams=[]
for base in (old/'pq01',old/'score/fresh01',Path('sample1')):
    h=read(base/'inputs.json')
    streams.extend(row['seed_hash'] for row in h.values())
require(len(set(streams))==len(streams)==192,'RNG isolation')
save(out/'quality.json',dict(passed=True,angular=True,constants=True,translation=True,SE=True,streams=len(set(streams))))
