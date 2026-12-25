"""Independent Monte Carlo measurement of the internal Casimir, same boundaries."""
import json,hashlib
from direct import OUT, THETAS, QuadratureStrang2, advance, estimate, G, np

ROOT = 2026121320
DT = .04
BATCHES = 40
POP = 384

def flavor(p,r):
    n=p.n
    def f(z):
        return .5*(abs(z.trace(axis1=1,axis2=2))**2 + np.sum(abs(z)**2,axis=(1,2)))
    # Evaluate the determinant-weighted inverse as cofactors, including singular R.
    a=np.empty_like(r)
    for i in range(n):
        for j in range(n):
            a[:,i,j]=(-1)**(i+j)*np.linalg.det(np.delete(np.delete(r,j,axis=1),i,axis=2))
    t=abs(np.linalg.det(r))**2
    aa=n-f(r)
    ba=t*n-f(a)
    return np.stack([1+t,aa+ba,1-t,aa-ba],axis=1)

def sample(p,k):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([ROOT,p.n,k])))
    z=np.zeros((POP,p.n,p.n),complex)
    norm=1.
    out=[]
    for step in range(1,round(THETAS[-1]/DT)+1):
        z,w=advance(p.layer(rng.standard_normal((POP,p.n_fields))),z)
        norm*=w.mean()
        if any(step==round(t/DT) for t in THETAS):
            out.append(norm*(w@flavor(p,z))/w.sum())
        cdf=w.cumsum()
        z=z[np.searchsorted(cdf,(np.arange(POP)+rng.random())*cdf[-1]/POP)]
    return np.stack(out)

if __name__=='__main__':
    for n in [3,4]:
        p=QuadratureStrang2(n,G,DT,backend='numba')
        raw=np.stack([sample(p,k) for k in range(BATCHES)])
        if not np.all(np.isfinite(raw)) or not np.array_equal(sample(p,0),raw[0]):
            raise ArithmeticError("nonfinite or replay error")
        values,errors=estimate(raw)
        print(n,values[:,:2],errors[:,:2],flush=True)
        data=dict(n=n,g=G,theta=THETAS,dt=DT,root=ROOT,batches=BATCHES,walkers=POP,
                  sha256={s:hashlib.sha256((OUT/s).read_bytes()).hexdigest() for s in ['direct.py','flavor.py']},
                  values=values[:,:2].tolist(),se=errors[:,:2].tolist(),raw=raw.tolist())
        (OUT/f'flavor_n{n}.json').write_text(json.dumps(data,allow_nan=False,indent=1),encoding='utf-8')
