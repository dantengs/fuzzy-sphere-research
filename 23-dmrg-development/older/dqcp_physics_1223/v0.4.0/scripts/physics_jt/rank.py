"""Kinematic AB rank limits for *all* half-orbital cuts, including the stress sector."""
from collections import Counter
from functools import lru_cache
from pathlib import Path

from fsdmrg import ed
from fsdmrg.targets import TARGETS_AB
from multiplet_bounds import AB, current_channels, dimension, summarize, SIZES

from report import check, write


def segments(n, indices):
    """Build SU2 tensor-product multiplicities by adding one A/B segment."""
    current = Counter({(0,0,0,0): 1})
    yield current
    for length, i in enumerate(indices, start=1):
        z = 2*(i//2)+1-n
        new = Counter()
        for (p, l, a, b), count in current.items():
            new[p,l,a,b] += count
            new[p+2,l+2*z,a,b] += count
            for d in (-1, 1):
                x, y = (a+d,b) if i%2 == 0 else (a,b+d)
                if min(x,y) >= 0:
                    new[p+1,l+z,x,y] += count
        check(sum(f*dimension(a,b,AB) for (_,_,a,b),f in new.items()) == 4**length,
              "bad segment decomposition")
        yield new
        current = new


@lru_cache(None)
def compatible(a,b,target):
    if target == "current":
        return current_channels(a,b,AB)
    check(target == "stress", "unsupported target")
    return {(a,b): 1}


def rank(left, right, n, target):
    z = TARGETS_AB[target]["two_lz"]
    size = single = 0
    for (p,m,a,b), width in left.items():
        capacity = sum(f*right[2*n-p,z-m,x,y] for (x,y),f in compatible(a,b,target).items())
        size += width*capacity
        single += min(width,capacity)
    return size, single


def exact_size(n, target):
    s = TARGETS_AB[target]
    x,y,lz = (s[k] for k in ("twos_a","twos_b","two_lz"))
    return sum((-1)**(i+j) * len(ed.sector_states(n,(2*n,lz,x+2*i,y+2*j)))
               for i in (0,1) for j in (0,1))


def rows(n):
    prefixes = list(segments(n,range(2*n)))
    expected = {}
    if n in SIZES:
        prior, = [r for r in summarize(n)["rows"]
                  if r["group"] == "SU2_AxSU2_B" and r["target"] == "current"]
    for target in ("stress", "current"):
        spec = TARGETS_AB[target]
        expected[target] = prefixes[-1][2*n,spec["two_lz"],spec["twos_a"],spec["twos_b"]]
        if n <= 6:
            check(exact_size(n,target) == expected[target], "Fock character mismatch")
    for length, right in enumerate(segments(n,reversed(range(2*n)))):
        cut = 2*n-length
        left = prefixes.pop()
        if not 0 < cut < 2*n:
            continue
        for target in ("stress", "current"):
            size, l = rank(left, right, n, target)
            other, r = rank(right, left, n, target)
            check(size == other == expected[target], "inconsistent sector dimension")
            if target == "stress":
                check(l == r, "singlet ranks differ")
            if n in SIZES and cut == n and target == "current":
                check(l == prior["single_rank_upper"], "central character mismatch")
            yield dict(N=n,target=target,cut=cut,left=l,right=r,dimension=size)


def schedule(n, target, dims):
    """Propose skipping later *increases*, never declare convergence from this cap."""
    if n not in (4, 6, 7, 8, 10) or not dims or any(a >= b for a,b in zip(dims,dims[1:])):
        raise ValueError("expect a tested size and an increasing single-root schedule")
    bound = max(max(r["left"],r["right"]) for r in rows(n) if r["target"] == target)
    for step, width in enumerate(dims):
        if width >= bound:
            return dims[:step+1], bound
    return dims, bound


if __name__ == "__main__":
    all_rows = []
    for n in (4, 6, 7, 8, 10):
        data = list(rows(n))
        for target in ("current", "stress"):
            s = [r for r in data if r["target"] == target]
            print("RANK", n, target, max(r["left"] for r in s), max(r["right"] for r in s),
                  s[0]["dimension"])
        all_rows.extend(data)
    write(Path("limits.csv"), all_rows)
