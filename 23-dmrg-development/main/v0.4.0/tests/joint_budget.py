"""Preflight dense joint storage from full multiplicities before any Gram allocations."""
from collections import Counter
from spin_dmrg.sweep import reachable
from spin_dmrg.environment import partner


for N in (4,6,7,8):
    left,right = reachable(N)
    for k in range(1,N):
        widths = Counter()
        for q,m in left[k].items():
            widths[q[0]] += m*right[k].get(partner(q,N),0)
        p = sum(w*(w+widths[n+1]) for n,w in widths.items())
        d = sum(widths.values())
        cost = 8*(p+6*max(widths.values())**2+3*d*widths[2*k])
        print(N,k,d,widths[2*k],cost,flush=True)
