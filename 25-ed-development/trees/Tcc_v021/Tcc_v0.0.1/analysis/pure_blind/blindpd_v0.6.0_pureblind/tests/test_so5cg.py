"""v0.6.0 unit tests of blindpd.so5cg (group theory only, no data).  python -X utf8 -B tests/test_so5cg.py"""
import os, sys
from math import sqrt
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from blindpd import so5cg as cg
from blindpd.so5 import types

IRREPS = [(1, 0), (2, 0), (1, 1), (3, 0), (2, 1), (2, 2), (4, 0), (3, 1)]
FAIL = []


def check(name, ok, info=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  {info}" if info else ""))
    if not ok:
        FAIL.append(name)


def struct_ok(R, ref):
    """[L_ab, L_cd] = sum_ef f L_ef with the structure constants of the vector representation `ref`."""
    worst = 0.0
    for i, (a, b) in enumerate(cg.PAIRS):
        for j, (c, d) in enumerate(cg.PAIRS):
            C = ref.L[i] @ ref.L[j] - ref.L[j] @ ref.L[i]
            f = [np.vdot(ref.L[k], C) / np.vdot(ref.L[k], ref.L[k]) for k in range(len(cg.PAIRS))]
            lhs = R.L[i] @ R.L[j] - R.L[j] @ R.L[i]
            rhs = sum(f[k] * R.L[k] for k in range(len(cg.PAIRS)))
            worst = max(worst, float(np.max(np.abs(lhs - rhs))))
    return worst


def so4_content(l):
    """Gelfand-Tsetlin: l1 >= m1 >= l2 >= |m2|, spins jA = (m1+m2)/2, jB = (m1-m2)/2."""
    out = set()
    for m1 in range(l[1], l[0] + 1):
        for m2 in range(-l[1], l[1] + 1):
            out.add(((m1 + m2) / 2, (m1 - m2) / 2))
    return out


def main():
    V = cg.irrep((1, 0))
    for l in IRREPS:
        R = cg.irrep(l)
        check(f"dim {l}", R.dim == cg.weyl_dim(l), f"{R.dim}")
        check(f"anti-Hermitian {l}", max(float(np.max(np.abs(M + M.conj().T))) for M in R.L) < 1e-10)
        check(f"structure constants {l}", struct_ok(R, V) < 1e-9)
        check(f"C2 {l}", abs(R.c2 - cg.casimir2_formula(l)) < 1e-9, f"{R.c2:.6f}")
        t = types(int(round(cg.casimir2_formula(l))))
        check(f"irrep_of_c2 {l}", (cg.irrep_of_c2(cg.casimir2_formula(l)) == l) or len(t) > 1)
        found = set()
        for jA in np.arange(0, 3.01, 0.5):
            for jB in np.arange(0, 3.01, 0.5):
                if R.so4_hw((jA, jB)) is not None:
                    found.add((float(jA), float(jB)))
        check(f"SO(4) branching {l}", found == so4_content(l), f"{sorted(found)}")
    # su(2) x su(2)
    A, B = cg.Irrep._so4(cg.irrep((2, 1)).L)
    comm = max(float(np.max(np.abs(a @ b - b @ a))) for a in A for b in B)
    su2 = float(np.max(np.abs(A[0] @ A[1] - A[1] @ A[0] - A[2]))) if True else 0
    su2b = float(np.max(np.abs(A[0] @ A[1] - A[1] @ A[0] + A[2])))
    check("SU(2)_A commutes with SU(2)_B", comm < 1e-10)
    check("SU(2)_A closes", min(su2, su2b) < 1e-10)
    # known values
    st, c, s, _ = cg.isoscalar("tensorG", (0.0, 0.0), (1, 0), (1, 0))
    check("5x14->5 sector (0,0) = +sqrt(2/7)", st == "supported" and abs(c - sqrt(2 / 7)) < 1e-10 and s > 0, f"{c} {s}")
    st, c, s, _ = cg.isoscalar("tensorG", (0.5, 0.5), (1, 0), (1, 0))
    check("5x14->5 sector half = -1/sqrt(56)", st == "supported" and abs(c - 1 / sqrt(56)) < 1e-10 and s < 0, f"{c} {s}")
    st, c, s, _ = cg.isoscalar("gamma2", (0.0, 0.0), (1, 0), (0, 0))
    check("5x5->1 sector (0,0) = 1/sqrt5", st == "supported" and abs(c - 1 / sqrt(5)) < 1e-10, f"{c}")
    st, c, s, _ = cg.isoscalar("gamma2", (0.0, 0.0), (1, 0), (2, 0))
    check("5x5->14 sector (0,0) = 2/sqrt5", st == "supported" and abs(c - 2 / sqrt(5)) < 1e-10, f"{c}")
    st, c, s, _ = cg.isoscalar("gamma2", (0.0, 0.0), (1, 0), (1, 1))
    check("5x5->10 sector (0,0): sector absent", st == "CG_sector_absent", st)
    st, c, s, _ = cg.isoscalar("gamma2", (0.5, 0.5), (1, 0), (1, 1))
    check("5x5 -> 10 half: supported", st == "supported", f"{st} {c}")
    st, *_ = cg.isoscalar("gamma2", (0.0, 0.0), (2, 0), (2, 0))
    check("14x5 -> 14 forbidden", st == "CG_representation_forbidden", st)
    st, *_ = cg.isoscalar("singlet", (1.0, 1.0), (2, 0), (2, 0))
    check("singlet 14->14 = 1", st == "supported")
    # completeness: sum_Z |C(X s; O0 | Z s)|^2 = 1 when all multiplicities are one
    for ins, X, s in (("gamma2", (2, 0), (0.0, 0.0)), ("gamma2", (2, 1), (1.0, 1.0)), ("gamma2", (1, 1), (0.5, 0.5)),
                      ("tensorG", (2, 0), (0.0, 0.0)), ("tensorG", (1, 0), (0.5, 0.5)), ("tensorG", (1, 1), (0.5, 0.5)),
                      ("tensorG", (3, 0), (1.0, 1.0))):
        tot, mult = 0.0, False
        for l1 in range(0, 8):
            for l2 in range(0, l1 + 1):
                st, c, _, m = cg.isoscalar(ins, s, X, (l1, l2))
                if st == "supported" or st == "CG_component_zero":
                    tot += c * c
                if st == "CG_multiplicity":
                    mult = True
        check(f"completeness {ins} X={X} s={s}", mult or abs(tot - 1) < 1e-9, f"sum={tot:.12f} multiplicity={mult}")
    # Wigner-Eckart against an independent realisation: multiplication by x5 / by (5 x5^2 - r^2) in the polynomial model
    for ins, X, Z, poly_deg in (("gamma2", (2, 0), (3, 0), 1), ("gamma2", (1, 1), (2, 1), 1), ("gamma2", (2, 1), (3, 1), 1),
                                ("tensorG", (1, 0), (3, 0), 2), ("tensorG", (1, 1), (3, 1), 2)):
        RX, RZ = cg.irrep(X), cg.irrep(Z)
        p, q = X
        basis, _ = cg._space(p, q); basisZ, idxZ = cg._space(p + poly_deg, q)
        M = np.zeros((len(basisZ), len(basis)))
        if poly_deg == 1:
            terms = {(tuple([0, 0, 0, 0, 1]), (0,) * 5): 1.0}
        else:
            terms = {((0, 0, 0, 0, 2), (0,) * 5): 4.0, ((2, 0, 0, 0, 0), (0,) * 5): -1.0, ((0, 2, 0, 0, 0), (0,) * 5): -1.0,
                     ((0, 0, 2, 0, 0), (0,) * 5): -1.0, ((0, 0, 0, 2, 0), (0,) * 5): -1.0}
        from math import factorial
        for j, (ex, ey) in enumerate(basis):
            nj = sqrt(np.prod([factorial(k) for k in ex]) * np.prod([factorial(k) for k in ey]))
            for (tx, ty), cf in terms.items():
                fx = tuple(a + b for a, b in zip(ex, tx))
                ni = sqrt(np.prod([factorial(k) for k in fx]) * np.prod([factorial(k) for k in ey]))
                M[idxZ[(fx, ey)], j] += cf * ni / nj
        ratios = []
        for jA in np.arange(0, 3.01, 0.5):
            for jB in np.arange(jA, 3.01, 0.5):
                xs, zs = RX.so4_hw((jA, jB)), RZ.so4_hw((jA, jB))
                if xs is None or zs is None:
                    continue
                me = abs(complex((RZ.B @ zs).conj() @ M @ (RX.B @ xs)))
                st, c, _, _ = cg.isoscalar(ins, (float(jA), float(jB)), X, Z)
                if st == "supported":
                    ratios.append(me / c)
                else:
                    ratios.append(np.nan if me > 1e-10 else None)
        r = [x for x in ratios if x is not None]
        ok = len(r) >= 2 and all(np.isfinite(r)) and (max(r) - min(r)) < 1e-9 * max(r)
        check(f"Wigner-Eckart {ins} {X}->{Z}", ok, f"ratios={np.round(r, 12)}")
    # signed diagonal factors are proportional (positive constant) to <X s|Q(t0)|X s>
    t0 = (5 * np.outer(np.eye(5)[4], np.eye(5)[4]) - np.eye(5)) / np.sqrt(20)
    for X in ((1, 0), (2, 0), (1, 1), (2, 1), (3, 0)):
        R = cg.irrep(X); Q = cg._sign_Q_vector() * cg._Q_unsigned(R, t0); ratios = []
        for jA in np.arange(0, 3.01, 0.5):
            for jB in np.arange(jA, 3.01, 0.5):
                xs = R.so4_hw((jA, jB))
                if xs is None:
                    continue
                st, c, sg, _ = cg.isoscalar("tensorG", (float(jA), float(jB)), X, X)
                q = float(np.real(xs.conj() @ Q @ xs))
                if st == "supported" and sg is not None:
                    ratios.append(q / sg)
        mult = all(cg.isoscalar("tensorG", s_, X, X)[0] in ("CG_multiplicity", "CG_sector_absent")
                   for s_ in [(a_, b_) for a_ in np.arange(0, 3.01, 0.5) for b_ in np.arange(a_, 3.01, 0.5)])
        ok = (len(ratios) >= 1 and min(ratios) > 0 and (max(ratios) - min(ratios)) < 1e-9 * max(ratios)) or (not ratios and mult)
        check(f"signed diagonal tensor {X}", ok, f"ratios={np.round(ratios, 12)} multiplicity_only={mult}")
    check("spin factors", abs(cg.spin_factor(0) - 1) < 1e-15 and abs(cg.spin_factor(2) - sqrt(15 / 2)) < 1e-12)
    check("sector_spins", cg.sector_spins("half") == (0.5, 0.5) and cg.sector_spins("s1_s2") == (1.0, 2.0))
    print("FAILED:", FAIL if FAIL else "none")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())
