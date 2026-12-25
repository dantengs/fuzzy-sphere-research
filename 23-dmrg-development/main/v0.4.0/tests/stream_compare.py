"""Synthetic random complete-path pair for independent validation-process RSS tests."""
from collections import Counter
import json
import resource
import sys
from time import monotonic

import numpy as np

from test_verify import pair
from spin_dmrg.verify import verify


def fixture(N):
    if N not in (7,8):
        raise ValueError('N=7,8 only')
    sites = pair(N)
    # Give each reachable label its full common rank, bounded on the suffix
    # by the two available root columns. Distinct coupling paths are orthogonal.
    zero = (0,0,0,0)
    target = (2*N,0,0,0)
    dims = [{zero:1}]
    for site in sites:
        counts = Counter()
        for p,n,q,k in site:
            counts[q] += dims[-1][p]
        dims.append(counts)
    end = {target:2}
    for i in reversed(range(N)):
        counts = Counter()
        for p,n,q,k in sites[i]:
            counts[p] += end[q]
        for q in end:
            dims[i+1][q] = min(end[q],dims[i+1][q])
        end = counts
    rng = np.random.default_rng(6400+N)
    G = {zero:np.ones((1,1))}
    for i,site in enumerate(sites):
        H = {}
        for key in site:
            p,_,q,_ = key
            A = site[key] = rng.normal(size=(dims[i][p],dims[i+1][q])) / np.sqrt(dims[i][p])
            H[q] = H.get(q,0.) + A.T@G[p]@A
        G = H
    T = np.linalg.cholesky(G[target])
    for key,A in sites[-1].items():
        sites[-1][key] = np.linalg.solve(T,A.T).T
    return sites, [sum(d.values()) for d in dims]


if __name__=='__main__':
    N,streamed = map(int,sys.argv[1:3])
    sites,dims = fixture(N)
    init = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    start = monotonic()
    rows = verify(sites, .957361 if N==7 else .8903705662882018,4,streamed=bool(streamed))
    print(json.dumps(dict(N=N,streamed=streamed,bond=dims,checks=rows,
                          elapsed=monotonic()-start,initial_peak_kib=init,
                          peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),allow_nan=False))
