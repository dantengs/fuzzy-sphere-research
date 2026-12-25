"""Design check only. No configuration files, correlators or spectral data are read."""
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path
import json
import sys


def multiplicities(n):
    # Number of ordered n-draw samples with exactly u distinct labels.
    ways = [1] + [0]*n
    for length in range(n):
        for u in range(length+1, 0, -1):
            ways[u] = u*ways[u] + (n-u+1)*ways[u-1]
        ways[0] = 0
    assert sum(ways) == n**n
    assert sum(u*v for u, v in enumerate(ways)) == n*(n**n - (n-1)**n)
    return ways


def exact(n, p, ways):
    # Cross-check at the threshold via a separate inclusion-exclusion formula.
    if p <= n:
        assert ways[p] == comb(n, p)*sum(
            (-1)**(p-i)*comb(p, i)*i**n for i in range(p+1))
    return dict(prob_forced_singular=sum(ways[:p+1])/n**n,
                prob_not_forced=sum(ways[p+1:])/n**n)


def check():
    for n in range(1, 7):
        truth = Counter(len(set(t)) for t in product(range(n), repeat=n))
        assert multiplicities(n) == [truth[u] for u in range(n+1)]
    # Import only to reproduce the frozen chain multiplicities.
    root = Path(__file__).resolve().parents[2]/"dqcp_standalone"
    sys.path.insert(0, str(root))
    from frontend.physical_statistics import masks, BOOT, SEED, NAMES
    import numpy as np
    assert (BOOT, SEED) == (8192, 2026121301)
    assert (len(NAMES["tensor_T"]), len(NAMES["dJ"])) == (3, 4)
    counts = {"two": 2, "tensor_T": 3, "dJ": 4}
    p = {label: 16*d*(d+1)//2 for label, d in counts.items()}
    results = dict(bootstrap=BOOT, seed=SEED, dimensions=p, roles={})
    cut = 1+128+256
    for role, n in (("train", 128), ("held", 256)):
        ways = multiplicities(n)
        results["roles"][role] = dict(
            n=n, expected_distinct=n*(1-((n-1)/n)**n),
            original_rank_upper_bound=n-1,
            exact={k: exact(n, d, ways) for k, d in p.items()}, draws={})
    for size in (8, 12):
        for role, mat in zip(("train", "held"), masks(size, 128, 256)):
            a = mat[cut:]
            assert len(a) == BOOT and np.all(a.sum(axis=1) == a.shape[1])
            u = np.count_nonzero(a, axis=1)
            results["roles"][role]["draws"][size] = dict(
                distinct_min=int(u.min()), distinct_max=int(u.max()),
                distinct_mean=float(u.mean()),
                forced_singular={k: int((u <= d).sum()) for k, d in p.items()})
    return results


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, allow_nan=False))
