"""Validation only. No many-body eigensolver. This module may enumerate small sectors."""
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
from scipy.special import eval_legendre

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reference"))
from dqcp_v2 import ed
from dqcp_v2.operators import orbital_generators, pair_modes
from states import Local, sampler, CHANNELS

LABELS = ((0, 0, 1), (1, 3, 1), (0, 2, -1), (2, 0, 1))


def rotate_project(n, basis, ell):
    """P^ell_00 between M=0 bras and kets. Use orbital minors, no L^2 eigensolver."""
    plus = orbital_generators(n)[1].real
    fillings = [[tuple(i for i in range(n) if x & (1 << (4*i+f)))
                 for f in range(4)] for x in basis]
    sign = []
    for x in basis:
        seq = [j % 4 for j in range(4*n) if x & (1 << j)]
        sign.append((-1)**sum(f > h for j, f in enumerate(seq) for h in seq[j+1:]))
    by_fill = {}
    for i, occ in enumerate(fillings):
        by_fill.setdefault(tuple(map(len, occ)), []).append(i)
    result = np.zeros((len(basis), len(basis)))
    # J <= N(N-1) from 2N particles of spin (N-1)/2.
    for z, w in zip(*np.polynomial.legendre.leggauss((n*(n-1)+ell)//2+1)):
        r = expm(-np.arccos(z)*(plus-plus.T)/2)
        for sizes, ix in by_fill.items():
            coeff = (2*ell+1)*w*eval_legendre(ell, z)/2
            mat = np.full((len(ix), len(ix)), coeff)
            for f, size in enumerate(sizes):
                if size:
                    a = np.array([fillings[i][f] for i in ix])
                    mat *= np.linalg.det(r[a[:, None, :, None], a[None, :, None, :]])
            result[np.ix_(ix, ix)] += mat
    return result*np.outer(sign, sign)


def check(n):
    basis, h = ed.hamiltonian(n, 1.)
    size, unrank = sampler(n)
    assert tuple(unrank(i) for i in range(size)) == basis
    model = Local(n, 1.)
    test_h = np.eye(size)*model.shift
    lookup = {x: i for i, x in enumerate(basis)}
    for i, x in enumerate(basis):
        for y, w in model.row(x)[0]:
            test_h[i, lookup[y]] += w*model.unit
    err = np.max(abs(h.toarray()-test_h))
    assert err < 1.e-12
    l2 = ed.angular_momentum_squared(basis, n)
    c2 = ed.so5_casimir(basis, n)
    ph = ed.particle_hole_parity(basis, basis, n)
    a = np.array([model.power(x, 0) for x in basis])
    assert abs(a[:, 0]@a[:, 0] - 6/((n+2)*(n+3))) < 1.e-13
    # Independent PH symmetrization of the quadrupole.
    q = sum((3*(t-n+1)**2-n*(n-1))*ed.pair_operator(basis, [mode])
            for t, mode in enumerate(pair_modes(n, 0)))
    assert np.linalg.norm((q+ph@q@ph.T)@a[:, 0]/(2*n*(n-1))-a[:, 3]) < 1.e-12
    projectors = [rotate_project(n, basis, ell) for ell in range(3)]
    worst = 0.
    for ell, p in enumerate(projectors):
        worst = max(worst, np.linalg.norm(p@p-p), np.linalg.norm(p.T-p),
                    np.linalg.norm(l2@p-ell*(ell+1)*p))
    for name, (ell, c, parity), v in zip(CHANNELS, LABELS, a.T):
        info = ed.classify_quantum_numbers(v, a[:, 0], l2, c2, ph, tolerance=1.e-10)
        assert info["status"] == "RESOLVED" and info["L"] == ell
        assert abs(info["C2"]-c) < 1.e-10 and info["P_phys"] == parity
        norm = np.linalg.norm(v)
        worst = max(worst, np.linalg.norm(projectors[ell]@v-v)/norm,
                    *(d["residual"] for d in info["diagnostics"].values()))
        print(name, (ell, c, parity), "norm", norm)
    # A fixed M=0 vector outside the scalar block must fail the ell=0 check.
    assert np.linalg.norm(projectors[0]@a[:, 1]) < 1.e-11
    for k in range(1, 5):
        prev = a
        a = np.array([model.power(x, k) for x in basis])
        assert np.max(abs(a - (h@prev-model.shift*prev)/model.unit)) < 2.e-12
    assert worst < 1.e-10
    print(f"N={n} | dim {size} | max H error {err:.3g} | max symmetry error {worst:.3g}")


if __name__ == "__main__":
    for count in (3, 4):
        check(count)
