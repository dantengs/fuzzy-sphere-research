"""Direct boundary energies in two exchange sectors. No ED or fits in this file.
Orbitals j, flavour order (up0, up1, down0, down1), normal ordered V0=1.
Columns per observation are Z+, H+, Z-, H-, in common normalisation.
"""
import sys, json, platform, hashlib, argparse
from pathlib import Path
import numpy as np
import scipy, numba

OUT = Path(__file__).resolve().parent
REF = OUT.parents[1] / 'dqcp_standalone' / 'reference'
sys.path.insert(0, str(REF))
from dqcp_v2.propagator import QuadratureStrang2

THETAS = (0.64, 1.28, 1.92)
DTS = (0.04, 0.02)
SEED = 2026121319
G = 1.0
BATCHES = 64
POP = 512

def advance(layer, r):
    """Propagate the frame (I,R)^T, then remove the right factor M."""
    m = layer[:, ::2, ::2] + layer[:, ::2, 1::2] @ r
    y = layer[:, 1::2, ::2] + layer[:, 1::2, 1::2] @ r
    return np.linalg.solve(m.transpose(0,2,1), y.transpose(0,2,1)).transpose(0,2,1), abs(np.linalg.det(m))**2

def obs(p, r):
    """Two exact Wick contractions for a given field path, divided by the AA overlap."""
    n = p.n
    u = p.u_hat
    def form(z):
        v = ((z @ u.T)*u.T.conj()).sum(axis=1)
        return abs(v)**2 @ (p.rho**2)
    dr = np.linalg.det(r)
    t = abs(dr)**2
    if np.max(t) > 1 + 1e-10:
        raise ArithmeticError("Contraction test failed")
    # The cofactor matrix is evaluated without inverting R.
    if n == 3:
        adj = np.stack([np.cross(r[:,(i+1)%3,:], r[:,(i+2)%3,:]) for i in range(3)],axis=2)
    else:
        adj = np.empty_like(r)
        for i in range(n):
            for j in range(n):
                adj[:,i,j]=(-1)**(i+j)*np.linalg.det(np.delete(np.delete(r,j,axis=1),i,axis=2))
    d = (2-p.g)*(2*n-1)
    aa = d - p.g*form(r)
    ba = t*d - p.g*form(adj)
    return np.stack((1+t, aa+ba, 1-t, aa-ba),axis=1)

def simulate(p, batch, pop=POP):
    """Independent random populations. Propagate from A and form even/odd left overlaps."""
    rng = np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([SEED,p.n,round(10000*p.dt),batch])))
    r = np.zeros((pop,p.n,p.n),complex)
    steps = [round(t/p.dt) for t in THETAS]
    scale = 1.
    out = []
    for step in range(1,steps[-1]+1):
        r,w = advance(p.layer(rng.standard_normal((pop,p.n_fields))),r)
        mean_w = w.mean()
        scale *= mean_w
        if step in steps:
            out.append(scale * (w @ obs(p,r)) / (pop*mean_w))
        if step < steps[-1]:
            cdf = np.cumsum(w)
            r = r[np.searchsorted(cdf, (np.arange(pop)+rng.random())*(cdf[-1]/pop))]
    return np.stack(out)

def estimate(y):
    total = y.sum(axis=0)
    def energies(a):
        ep,em = a[...,1]/a[...,0], a[...,3]/a[...,2]
        return np.stack((ep,em,em-ep,a[...,2]/a[...,0]),axis=-1)
    jk = energies(total-y)
    se = np.sqrt((len(y)-1)*np.mean((jk-jk.mean(axis=0))**2, axis=0))
    return energies(total), se

def main(n):
    output = OUT/f'mc_n{n}.json'
    src = [Path(__file__)] + [REF/'dqcp_v2'/s for s in ('propagator.py','model.py')]
    result = dict(n=n,g=G,root=SEED,rng='PCG64DXSM',batches=BATCHES,walkers=POP,theta=THETAS,
                  versions=[platform.platform(),sys.version,np.__version__,scipy.__version__,numba.__version__],
                  sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in src},runs=[])
    for dt in DTS:
        p = QuadratureStrang2(n,G,dt,backend='numba')
        y = np.stack([simulate(p,b) for b in range(BATCHES)])
        if not np.isfinite(y).all() or (y[:,:,[0,2]]<=0).any():
            raise ArithmeticError("Invalid sample")
        if not np.array_equal(simulate(p,0),y[0]):
            raise ArithmeticError("Replay failed")
        a,se=estimate(y)
        print('dt',dt,'rows: even,odd,gap,ratio',flush=True)
        for theta,u,v in zip(THETAS,a,se):
            print(theta, u, v,flush=True)
        result['runs'].append(dict(dt=dt,values=a.tolist(),se=se.tolist(),raw=y.tolist()))
    output.write_text(json.dumps(result,allow_nan=False,indent=1),encoding='utf-8')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n',type=int,choices=(3,4),default=3)
    main(parser.parse_args().n)
