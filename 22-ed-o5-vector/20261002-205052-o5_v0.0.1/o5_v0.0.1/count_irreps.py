"""Exact characters for wedge^N(V_{(N-1)/2} tensor (1 + 5)).

Research-only integer counts; no Hamiltonian, eigenvectors, or energy calculation.
O(5) labels: integer orthonormal highest weight (a,b), a >= b >= 0,
and central inversion parity (-1)^number_of_vector_fermions.
"""
from collections import defaultdict
from itertools import combinations
from functools import lru_cache
from math import comb
from pathlib import Path
import csv
import json
import time


ROOTS = [(1, -1), (0, 1), (1, 0), (1, 1)]
DEN = defaultdict(int)
for mask in range(16):
    x = sum(ROOTS[i][0] for i in range(4) if mask >> i & 1)
    y = sum(ROOTS[i][1] for i in range(4) if mask >> i & 1)
    DEN[x, y] += (-1) ** mask.bit_count()
DEN = {k: v for k, v in DEN.items() if v}
FLAVOURS = [(0, 0, 0), (1, 0, 1), (-1, 0, 1),
            (0, 1, 1), (0, -1, 1), (0, 0, 1)]


def dimension(a, b):
    return (a-b+1)*(a+b+2)*(2*a+3)*(2*b+1)//6


@lru_cache(None)
def kostant_partition(x, y):
    # Counts r(e1-e2) + s(e2) + t(e1) + u(e1+e2) = (x,y).
    if x < 0:
        return 0
    return sum(y+r-u >= 0 for r in range(x+1) for u in range(x-r+1))


@lru_cache(None)
def irrep_weight(a, b, x, y):
    """Independent Kostant formula, signed permutations of lambda+rho."""
    rho2 = (3,1)
    lamrho2 = (2*a+3,2*b+1)
    total = 0
    for swap in (0,1):
        v = lamrho2[::-1] if swap else lamrho2
        for sx in (-1,1):
            for sy in (-1,1):
                dx = (sx*v[0] - (2*x+rho2[0]))//2
                dy = (sy*v[1] - (2*y+rho2[1]))//2
                total += (-1 if swap else 1)*sx*sy*kostant_partition(dx,dy)
    return total


def check_full_character(n, w, rows):
    rebuilt = defaultdict(int)
    for r in rows:
        a,b = r['lambda1'],r['lambda2']
        p = (1-r['parity'])//2
        dim = 0
        for x in range(-a,a+1):
            for y in range(-a,a+1):
                mult = irrep_weight(a,b,x,y)
                assert mult >= 0
                dim += mult
                if mult:
                    for m2 in range(-2*r['L'],2*r['L']+1,2):
                        rebuilt[m2,x,y,p] += mult*r['multiplicity']
        assert dim == dimension(a,b)
    assert dict(rebuilt) == dict(w), n


def weights(n):
    dp = [defaultdict(int) for _ in range(n+1)]
    dp[0][0, 0, 0, 0] = 1
    used = 0
    modes = [(m, x, y, p) for m in range(1-n, n, 2)
             for x, y, p in FLAVOURS]
    for m, x, y, p in modes:
        for k in range(min(used, n-1), -1, -1):
            for (mz, q1, q2, parity), count in dp[k].items():
                dp[k+1][mz+m, q1+x, q2+y, parity ^ p] += count
        used += 1
    w = dp[n]
    assert sum(w.values()) == comb(6*n, n)
    # Independent direct occupation enumeration at small sizes.
    if n <= 3:
        direct = defaultdict(int)
        for chosen in combinations(modes, n):
            key = (sum(c[0] for c in chosen), sum(c[1] for c in chosen),
                   sum(c[2] for c in chosen), sum(c[3] for c in chosen) % 2)
            direct[key] += 1
        assert dict(direct) == dict(w)
    return w


def decompose(n):
    t = time.perf_counter()
    w = weights(n)
    rows = []
    max_l = max(k[0] for k in w)//2
    for ell in range(max_l+1):
        for a in range(n+1):
            for b in range(a+1):
                for parity in (0, 1):
                    multiplicity = sum(sign*(w.get((2*ell, a+x, b+y, parity), 0)
                                              - w.get((2*ell+2, a+x, b+y, parity), 0))
                                       for (x, y), sign in DEN.items())
                    assert multiplicity >= 0, (n, ell, a, b, parity, multiplicity)
                    if multiplicity:
                        rows.append(dict(Norb=n, L=ell, lambda1=a, lambda2=b,
                                         parity=1-2*parity, irrep_dim=dimension(a,b),
                                         multiplicity=multiplicity))
    reconstructed = sum((2*r['L']+1)*r['irrep_dim']*r['multiplicity'] for r in rows)
    assert reconstructed == comb(6*n, n)
    if n <= 6:
        check_full_character(n, w, rows)
    summary = dict(Norb=n, raw_dimension=comb(6*n,n), reconstructed=reconstructed,
                   seconds=time.perf_counter()-t, nonempty_irrep_blocks=len(rows),
                   total_dimension_check='passed', nonnegative_multiplicity_check='passed',
                   direct_fock_weight_check='passed' if n <= 3 else 'not_run',
                   kostant_full_character_reconstruction='passed' if n <= 6 else 'not_run')
    for p, suffix in [(0, 'even'), (1, 'odd')]:
        summary['L0_zero_weight_'+suffix] = w.get((0,0,0,p),0)-w.get((2,0,0,p),0)
    for ell,a,b,p,label in [(0,0,0,1,'S_L0'), (0,1,0,-1,'phi_L0'),
                           (0,2,0,1,'tensor14_L0'), (1,1,1,1,'current10_L1'),
                           (2,0,0,1,'stress_L2')]:
        summary[label] = sum(r['multiplicity'] for r in rows
                             if (r['L'],r['lambda1'],r['lambda2'],r['parity']) == (ell,a,b,p))
    return rows, summary


if __name__ == '__main__':
    all_rows, summaries = [], []
    for n in range(2,13):
        rows, summary = decompose(n)
        all_rows.extend(rows)
        summaries.append(summary)
        print(json.dumps(summary), flush=True)
    folder = Path(__file__).resolve().parent
    (folder/'dimension_checks.json').write_text(json.dumps(summaries,indent=2)+'\n')
    with (folder/'irrep_multiplicities.csv').open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(all_rows[0]))
        writer.writeheader()
        writer.writerows(all_rows)
