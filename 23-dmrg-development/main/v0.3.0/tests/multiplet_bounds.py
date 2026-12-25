"""Exact integer counts for the cut between complete orbitals N/2 and N/2+1.

Run python -B tests/multiplet_bounds.py [N]. No input files or Hamiltonian.
Reuse the exterior character and Weyl differences of
beta_v0.3.3/research/so5_reduced_20260921/dimensions.jl and the two SU(2)
differences in tests/schmidt_symmetry_gain.py. Labels are (2s_A,2s_B) or
Sp(4) orthogonal weights (a,b), see arXiv:1006.2875, Table II and Eq. (25).
"""
import argparse
import json
from collections import Counter
from functools import lru_cache
from itertools import product


SIZES = (4, 6, 8)
AB = ((2, 0), (0, 2))
C2 = AB + ((1, 1), (1, -1))


def half_weights(N):
    """Coefficients of the exterior character in (particle count,2Lz,q1,q2)."""
    if N not in SIZES:
        raise ValueError("only N=4,6,8")
    w = Counter({(0, 0, 0, 0): 1})
    for z in range(1-N, 0, 2):
        for x, y in ((1, 0), (0, 1), (-1, 0), (0, -1)):
            w.update({(n+1, m+z, a+x, b+y): v for (n, m, a, b), v in w.items()})
    return w


def dimension(a, b, roots):
    if roots == AB:
        return (a+1)*(b+1)
    return (a-b+1)*(b+1)*(a+2)*(a+b+3)//6


def current_channels(a, b, roots):
    """Tensor with (2,0), i.e. an A triplet or the Spin(5) adjoint."""
    if roots == AB:
        return Counter((x, b) for x in range(abs(a-2), a+3, 2))
    # Racah-Speiser: adjoint weights are all roots plus two zeros.
    # Shift by rho=(2,1), drop walls, reflect into the dominant chamber.
    out = Counter({(a, b): 2})
    for (u, v), s in product(roots, (-1, 1)):
        x, y = a+2+s*u, b+1+s*v
        if not x*y or abs(x) == abs(y):
            continue
        sign = 1 if x*y > 0 else -1
        x, y = abs(x), abs(y)
        if x < y:
            x, y, sign = y, x, -sign
        out[x-2, y-1] += sign
    if min(out.values()) < 0 or sum(v*dimension(*k, roots) for k, v in out.items()) != 10*dimension(a, b, roots):
        raise ValueError("invalid adjoint product")
    return +out


def summarize(N):
    w = half_weights(N)

    @lru_cache(None)
    def global_weight(z, p, q):
        # Reflection of orbitals maps the right half to the left with 2Lz reversed.
        return sum(v*w[2*N-n, m-z, p-a, q-b] for (n, m, a, b), v in w.items())

    rows = []
    for group, roots in (("SU2_AxSU2_B", AB), ("Spin5", C2)):
        shifts = Counter({(0, 0): 1})
        for x, y in roots:
            shifts.subtract({(a+x, b+y): v for (a, b), v in shifts.items()})
        left = {}
        for n, m, a, b in w:
            if min(a, b) < 0 or (roots == C2 and a < b):
                continue
            copies = sum(s*w[n, m, a+x, b+y] for (x, y), s in shifts.items())
            if copies < 0:
                raise ValueError("negative multiplicity")
            if copies:
                left[n, m, a, b] = copies
        if sum(v*dimension(a, b, roots) for (_, _, a, b), v in left.items()) != 16**(N//2):
            raise ValueError("half-space dimension mismatch")

        for target, j in (("pair", 0), ("current", 1)):
            def count(z):
                return sum(s*global_weight(z, 2*j+x, y) for (x, y), s in shifts.items())

            size = single = joint = 0
            for (n, m, a, b), l in left.items():
                channels = current_channels(a, b, roots) if j else {(a, b): 1}
                r = sum(v*left.get((2*N-n, m-2*j, x, y), 0) for (x, y), v in channels.items())
                size += l*r
                single += min(l, r)
                joint += min(l, 2*r)
            # Cross-check fusion against the full weight convolution. Adjacent
            # magnetic weights give the exact-L multiplicity separately.
            exact = count(2*j) - count(2*j+2)
            if size != count(2*j) or not 0 < exact <= size:
                raise ValueError("global character mismatch")
            rows.append(dict(group=group, target=target, Lz=j, global_dim=size,
                             global_dim_L_equals_Lz=exact, single_rank_upper=single,
                             pair_left_rank_upper=joint if not j else None))
    return dict(N=N, left_orbitals=N//2, half_dimension=16**(N//2), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", nargs="?", type=int, choices=SIZES)
    args = parser.parse_args()
    records = [summarize(n) for n in (SIZES if args.N is None else (args.N,))]
    print(json.dumps(dict(checked=True, records=records,
                          scope="Reduced multiplets at fixed Lz before particle-hole selection. "
                                "Rank bounds do not impose exact L. Current uses the whole internal irrep."),
                     indent=2))
