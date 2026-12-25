"""Map spin-orbital operators onto spin-free (SU(2)-adapted) integrals for block2.

Spatial orbital  p = 2*(m-1) + seg,  seg A = flavours (1,3) -> 0,  seg B = flavours (2,4) -> 1.
Spin             up = flavours {1,2},  down = flavours {3,4}.
So the block2 spin SU(2) is the diagonal subgroup of SU(2)_A x SU(2)_B (both inside Sp(4)).

block2 SU2 convention (chemists' notation):
    O = e0 + sum_{pq} h_pq sum_s a+_{ps} a_{qs}
           + 1/2 sum_{pqrs} g_pqrs sum_{s,t} a+_{ps} a+_{rt} a_{st} a_{qs}
With g symmetric under (pq)<->(rs), the coefficient of a+_{p up} a+_{r dn} a_{s dn} a_{q up}
is exactly g_pqrs and the coefficient of a+_{p up} a_{q up} is h_pq.  `extract` reads them off
and `reconstruct` rebuilds the full spin-orbital operator; the round-trip error is the gate
(it also proves the operator is SU(2)-invariant and spin-free).
"""
from __future__ import annotations

import numpy as np

from .model import NF, Op

SEG = (0, 1, 0, 1)        # flavour (0-based) -> segment
SPIN = (0, 0, 1, 1)       # flavour -> 0 up, 1 down


def spin_orbital(p: int, s: int) -> int:
    m, seg = divmod(p, 2)
    f = {(0, 0): 0, (1, 0): 1, (0, 1): 2, (1, 1): 3}[(seg, s)]
    return NF * m + f


def split(o: int):
    m, f = divmod(o, NF)
    return 2 * m + SEG[f], SPIN[f]


def orbital_two_lz(nm: int) -> np.ndarray:
    """2*Lz of each spatial orbital (integers), used as block2 LZ orb_sym."""
    return np.array([2 * (p // 2) - (nm - 1) for p in range(2 * nm)], dtype=int)


def extract(op: Op, nm: int):
    K = 2 * nm
    h = np.zeros((K, K))
    g = np.zeros((K, K, K, K))
    for (a, b), v in op.one.items():
        (p, sa), (q, sb) = split(a), split(b)
        if sa == 0 and sb == 0:
            h[p, q] += v
    for (a, b, c, d), v in op.two.items():          # c+_a c+_b c_c c_d, a<b, c<d
        (pa, sa), (pb, sb), (pc, sc), (pd, sd) = split(a), split(b), split(c), split(d)
        if sorted((sa, sb)) != [0, 1] or sorted((sc, sd)) != [0, 1]:
            continue
        sign = 1.0
        # creators -> a+_{p up} a+_{r dn}
        if sa == 0:
            p, r = pa, pb
        else:
            p, r, sign = pb, pa, -sign
        # annihilators -> a_{s dn} a_{q up}
        if sc == 1:
            s_, q = pc, pd
        else:
            s_, q, sign = pd, pc, -sign
        g[p, q, r, s_] += sign * v
    return op.const, h, g


def reconstruct(e0: float, h: np.ndarray, g: np.ndarray, nm: int) -> Op:
    op = Op(const=e0)
    K = 2 * nm
    for p, q in zip(*np.nonzero(np.abs(h) > 1e-15)):
        for s in (0, 1):
            op.add_one(spin_orbital(p, s), spin_orbital(q, s), h[p, q])
    for p, q, r, s_ in zip(*np.nonzero(np.abs(g) > 1e-15)):
        v = 0.5 * g[p, q, r, s_]
        for s in (0, 1):
            for t in (0, 1):
                op.add_two(spin_orbital(p, s), spin_orbital(r, t), spin_orbital(s_, t), spin_orbital(q, s), v)
    return op.pruned(1e-15)


def op_difference(x: Op, y: Op) -> float:
    d = abs(x.const - y.const)
    for k in set(x.one) | set(y.one):
        d = max(d, abs(x.one.get(k, 0.0) - y.one.get(k, 0.0)))
    for k in set(x.two) | set(y.two):
        d = max(d, abs(x.two.get(k, 0.0) - y.two.get(k, 0.0)))
    return d


def lz_violation(g: np.ndarray, h: np.ndarray, nm: int) -> float:
    lz = orbital_two_lz(nm)
    bad = 0.0
    for p, q, r, s_ in zip(*np.nonzero(np.abs(g) > 1e-15)):
        if lz[p] + lz[r] != lz[q] + lz[s_]:
            bad = max(bad, abs(g[p, q, r, s_]))
    for p, q in zip(*np.nonzero(np.abs(h) > 1e-15)):
        if lz[p] != lz[q]:
            bad = max(bad, abs(h[p, q]))
    return bad


def to_spinfree(op: Op, nm: int, name: str = "op", tol: float = 1e-12):
    """Extract (e0, h, g); raise unless the spin-orbital round trip and Lz checks pass."""
    e0, h, g = extract(op, nm)
    g = 0.5 * (g + g.transpose(2, 3, 0, 1))          # symmetric under (pq)<->(rs)
    err = op_difference(reconstruct(e0, h, g, nm), op.pruned(1e-15))
    lzerr = lz_violation(g, h, nm)
    herm = max(np.max(np.abs(h - h.T)), np.max(np.abs(g - g.transpose(1, 0, 3, 2))))
    report = dict(name=name, roundtrip_error=err, lz_violation=lzerr, hermiticity_error=herm,
                  n_h=int(np.count_nonzero(np.abs(h) > 1e-15)), n_g=int(np.count_nonzero(np.abs(g) > 1e-15)))
    if err > tol or lzerr > tol or herm > tol:
        raise ValueError(f"spin-free gate failed: {report}")
    return e0, h, g, report
