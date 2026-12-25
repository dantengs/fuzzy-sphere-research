"""Determine complete Spin(5)-singlet layer dimensions before any allocations."""
from collections import Counter
import sys
from spin_dmrg.environment import partner
from spin_dmrg.sweep import reachable


def report(N):
    if N not in (4,6,8):
        raise ValueError(N)
    left,right = reachable(N)
    for k in range(1,N):
        counts = Counter()
        copies = 0
        for q,m in left[k].items():
            n = right[k].get(partner(q,N),0)
            if n:
                counts[q[0]] += m*n
                copies += m
        print(N,k,"copies",copies,"dimension",sum(counts.values()),"layers",sorted(counts.items()))


if __name__=="__main__":
    for arg in sys.argv[1:]:
        report(int(arg))
