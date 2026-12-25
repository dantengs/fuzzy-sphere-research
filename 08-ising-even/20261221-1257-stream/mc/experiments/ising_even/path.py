"""One-determinant path estimator for the fixed-order overlap G00.

path.py test                          deterministic toy checks
path.py diagnose /absolute/new.json    isolated N=7 variance audit, no draws

Only transfer_column and one_path are needed for sampling. The audit uses
exponential space to test the path proposal without drawing random numbers.
No spectrum, production samples, external reference, or order sum is used.
"""
from itertools import combinations
import json
import math
import os
from pathlib import Path
import sys

import numpy as np


LD = np.longdouble
PATHS = 512  # hypothetical iid paths *at each fixed order*
TARGET = LD("0.10")  # relative RMS of a fixed-order G00 mean, not an energy


def require(ok):
    if not ok:
        raise ArithmeticError("path diagnostic failed")


def bits(x):
    return bin(x).count("1")


def transfer_column(n, h, v0, v1, q):
    """Return D0 and a callable for T[:,x], T = I - (H + nh)/q.

    Ket x is a bit mask with orbitals ordered 0+,0-,1+,1-,... .
    Each channel has fixed orbital sum and O(n) possible pairs. The pair
    table has O(n²) entries. A column uses at most O(n³) pair products
    and O(n³) temporary keys, each key containing 2n bits. There is no
    determinant lookup table, cache of visited states or matrix of T.
    """
    d0 = sum(1 << (2*i) for i in range(n))
    channels = []
    for s in range(2*n-1):
        orbitals = range(max(0, s-n+1), min(n, s+1))
        y = {i: np.sqrt(LD(math.comb(n-1, i)*math.comb(n-1, s-i))) for i in orbitals}
        for v, w in ((v0, y), (v1, {i: (2*i-s)*y[i] for i in orbitals})):
            norm = sum(z*z for z in w.values())
            if not norm or not v:
                continue
            channel = []
            for i in orbitals:
                for a in (2*i, 2*i+1):
                    for b in (2*(s-i), 2*(s-i)+1):
                        if a >= b:
                            continue
                        # Antisymmetrize the rotated up/down pair. The norm
                        # above still sums over ordered orbital pairs.
                        amp = ((-1)**(b % 2)*w[i] - (-1)**(a % 2)*w[s-i])/2
                        if amp:
                            mask = (1 << a) | (1 << b)
                            between = (1 << b) - (1 << (a+1))
                            channel.append((mask, between, amp*np.sqrt(LD(v)/norm)))
            channels.append(channel)

    def column(x):
        out = {x: 1-2*LD(h)*bits(x & (d0 << 1))/q}
        for channel in channels:
            for pair, middle, a in channel:
                if x & pair != pair:
                    continue
                hole = x ^ pair
                removed = (-1)**bits(hole & middle)*a
                for new, span, b in channel:
                    if hole & new:
                        continue
                    z = hole | new
                    out[z] = out.get(z, LD(0))-removed*(-1)**bits(hole & span)*b/q
        # Combine all contributions to a transition *before* taking |T|.
        return {z: t for z, t in out.items() if t}

    return d0, column


def one_path(d0, column, uniforms):
    """One independent U[0,1) per step. Return a signed G00 contribution."""
    x, weight = d0, LD(1)
    for u in uniforms:
        require(0 <= u < 1)
        edges = column(x)
        s = sum(abs(t) for t in edges.values())
        threshold, cdf = LD(u)*s, LD(0)
        for z, t in edges.items():
            cdf += abs(t)
            if cdf > threshold:
                x = z
                weight *= np.copysign(s, t)
                require(np.isfinite(weight) and weight != 0)
                break
        else:
            raise ArithmeticError("invalid path quantile")
    return weight if x == d0 else LD(0)


# Everything below is an isolated small-system diagnostic, never sampler state.
def audit_matrix(n, h, v0, v1, q, d0, column):
    basis = [sum(1 << i for i in c) for c in combinations(range(2*n), n)
             if sum(i//2 for i in c) == n*(n-1)//2 and sum(c) % 2 == 0]
    ix = {x: i for i, x in enumerate(basis)}
    t = np.zeros((len(basis), len(basis)), dtype=LD)
    for x in basis:
        for z, amp in column(x).items():
            t[ix[z], ix[x]] = amp
    np.testing.assert_allclose(t, t.T, rtol=0, atol=2e-15)
    require(np.all(t.diagonal() > 0))
    # On D0 each odd channel yields v1/2 times D0 plus a two-flip
    # component of the same norm, orthogonal for different orbital sums.
    j = ix[d0]
    z = -q*t[:, j]
    z[j] += q
    c = (2*n-3)*LD(v1)/2
    np.testing.assert_allclose([z[j], z@z], [c, c*c+c*v1/2], rtol=2e-14, atol=2e-14)
    two = np.array([bits(x & (d0 << 1)) == 2 and
                    all(x & (3 << (2*i)) for i in range(n)) for x in basis], dtype=LD)
    two /= np.sqrt(LD(math.comb(n, 2)))
    np.testing.assert_allclose([two@z, q*(1-two@t@two)],
                               [-c/np.sqrt(LD(math.comb(n, 2))),
                                4*h+c*(1-4*LD(n-2)/(n*(n-1)))], rtol=2e-14, atol=2e-14)
    return t, j


def moments(t, j, orders):
    """Exact recurrences in extended precision, columns are source states.

    Write w for the product of signed T entries along a returning path.
    Any single-path estimator w/p with full support on nonzero returning
    paths has second moment sum(w²/p) >= sum(|w|)² by Cauchy-Schwarz.
    For the local rule p(y|x)=|T[y,x]|/s[x] each second-moment step is
    |T[y,x]|*s[x]. Grouping paths, controls and correlated samples are
    outside this bound.
    """
    a = abs(t)
    second = a*a.sum(axis=0)[None, :]
    x = y = z = np.eye(len(t), dtype=LD)[:, j]
    for m in range(max(orders)+1):
        if m in orders:
            yield m, x[j], y[j], z[j]
        if m < max(orders):
            x, y, z = t@x, a@y, second@z


def costs(mean, second):
    r = second/(mean*mean)-1
    require(np.isfinite(r) and r >= -2e-14)
    r = max(LD(0), r)  # possible roundoff at the sign-free bound
    return dict(second_moment=float(second), relative_rms_at_512=float(np.sqrt(r/PATHS)),
                iid_paths_at_target_continuous=float(r/TARGET**2))


def diagnose():
    n, h, v0, v1 = 7, 3.160, 9.5, 2.0
    q = 4*(n*h+v0/2*(n*n//4))
    beta = [0.4, 0.8, 1.2]
    orders = [math.floor(b*q+0.5) for b in beta]
    t, j = audit_matrix(n, h, v0, v1, q, *transfer_column(n, h, v0, v1, q))
    rows = []
    for m, mean, absolute, second in moments(t, j, orders):
        require(mean > 0 and absolute > 0 and second >= absolute**2*(1-LD("2e-14")))
        rows.append(dict(beta=beta[len(rows)], order=m, mean=float(mean),
                         absolute_sum=float(absolute), mean_sign=float(mean/absolute),
                         any_single_path_lower_bound=costs(mean, absolute**2),
                         local_proposal=costs(mean, second)))
    require([row["order"] for row in rows] == orders)
    return dict(method="fixed-order-G00-path-v1", N=n, h=h, v0=v0, v1=v1, q=q,
                dimension_audit_only=len(t), draws=0, iid_paths_per_fixed_order=PATHS,
                target_relative_rms=float(TARGET), levels=rows)


def test():
    n, h, v0, v1, q = 4, 0.625, 2.375, 0.875, 32.
    d0, column = transfer_column(n, h, v0, v1, q)
    t, j = audit_matrix(n, h, v0, v1, q, d0, column)
    # Exhaust the conditional quantile cells. Midpoints exercise the
    # actual path implementation without consuming any random numbers.
    def walk(x, us, p):
        if len(us) == 4:
            w = one_path(d0, column, us)
            return p*np.array([1, w, abs(w), w*w], dtype=LD)
        edges = column(x)
        s = sum(abs(v) for v in edges.values())
        total, left = np.zeros(4, dtype=LD), LD(0)
        for z, v in edges.items():
            mass = abs(v)/s
            total += walk(z, us+[left+mass/2], p*mass)
            left += mass
        return total
    _, mean, absolute, second = next(moments(t, j, [4]))
    np.testing.assert_allclose(walk(d0, [], LD(1)), [1, mean, absolute, second],
                               rtol=2e-14, atol=2e-14)
    require(costs(LD(1), LD(1))["relative_rms_at_512"] == 0)


if __name__ == "__main__":
    os.umask(0o077)
    np.seterr(all="raise")
    require(np.finfo(LD).nmant >= 63)
    if sys.argv[1:] == ["test"]:
        test()
    else:
        require(len(sys.argv) == 3 and sys.argv[1] == "diagnose")
        out = Path(sys.argv[2])
        require(out.is_absolute() and not out.exists())
        data = json.dumps(diagnose(), allow_nan=False, sort_keys=True)+"\n"
        with out.open("x", encoding="utf8") as f:
            f.write(data)
        require(out.read_text(encoding="utf8") == data)
