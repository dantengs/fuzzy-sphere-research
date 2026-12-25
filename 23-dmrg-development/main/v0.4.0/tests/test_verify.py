"""Compare Spin(5) to AB/QR conversion against direct ascending-mode Fock contraction."""
import json
import resource
import sys

import numpy as np

from fsdmrg import ed, model, verify_state
from spin_dmrg import fusion
from spin_dmrg.verify import verify


def pair(N):
    """Random reduced coefficients including repeated n=2 output channels."""
    rng = np.random.default_rng(4700+N)
    parents = {(0,0,0,0)}
    graph = []
    for i in range(N):
        here = []
        for p in sorted(parents):
            for n in range(5):
                for out,count in fusion.channels(p[1:3],n).items():
                    q = (p[0]+n,*out,p[3]+n*(2*i+1-N))
                    here.extend((p,n,q,k) for k in range(count))
        graph.append(here)
        parents = {key[2] for key in here}
    keep = {(2*N,0,0,0)}
    for i in reversed(range(N)):
        graph[i] = {k:rng.normal(size=(2 if i else 1,2)) for k in graph[i] if k[2] in keep}
        keep = {key[0] for key in graph[i]}
    return graph


def expand(sites, basis):
    N = len(sites)
    prev = {(0,0,0,0):np.ones((1,1,1))}
    for i,site in enumerate(sites):
        bits = (basis >> (4*i)) & 15
        prefix = basis & ((1 << (4*i+4))-1)
        _, first, order = np.unique(prefix,return_index=True,return_inverse=True)
        before, values = np.searchsorted(np.unique(prefix[first] & ((1 << (4*i))-1)),
                                         prefix[first] & ((1 << (4*i))-1)), bits[first]
        nxt = {}
        for (p,n,q,k),A in site.items():
            C = fusion.fuse(p[1:3],n)[q[1:3]][k]
            if q not in nxt:
                nxt[q] = np.zeros((len(first),C.shape[2],2))
            for s,t in enumerate(b for b in range(16) if bin(b).count('1') == n):
                use = values==t
                nxt[q][use] += C[:,s].T @ prev[p][before[use]] @ A
        prev = nxt
    return prev[2*N,0,0,0][order,0,:]


def test(N, streamed=False):
    if N not in (4,5,6):
        raise ValueError('small tests only')
    g = .957361
    sites = pair(N)
    states = ed.sector_states(N,(2*N,0,0,0))
    X,R = np.linalg.qr(expand(sites,states))
    for k,A in sites[-1].items():
        sites[-1][k] = np.linalg.solve(R.T,A.T).T
    rows = verify(sites,g,threads=2,streamed=streamed)
    errors = {}
    for name,op in [('H',model.hamiltonian(N,g)), ('L2',model.l_squared(N)),
                    ('C2',model.casimir_sp4(N)), ('parity',None)]:
        Y = ed.apply_columns(op,states,X) if op else verify_state._particle_hole(states,N,X)
        mu = np.sum(X*Y,axis=0)
        for key,ref in [('energy' if name=='H' else name,mu),
                        (name+'_residual',np.linalg.norm(Y-X*mu,axis=0))]:
            errors[key] = float(np.max(abs([r[key] for r in rows]-ref)))
    if not max(errors.values())<1e-10:
        raise AssertionError(errors)
    return dict(N=N,streamed=streamed,states=len(states),errors=errors,checks=rows,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == '__main__':
    print(json.dumps(test(int(sys.argv[1]),"--streamed" in sys.argv[2:]),allow_nan=False))
