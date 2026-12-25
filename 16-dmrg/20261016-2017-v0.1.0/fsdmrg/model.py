"""Four-flavour SO(5) DQCP fuzzy-sphere operators in second quantisation (pure Python).

Conventions are copied from FuzzifiED 1.3.0 (models/opterms.jl), which is the model used by
dqcp_dmrg v0.0.1 (src/operator_bridge.jl) and by Tcc:

* nm = N orbitals, m = 1..N, m_r = m - s - 1, s = (N-1)/2; four flavours f = 1..4.
* spin-orbital index (0-based)  o = 4*(m-1) + (f-1)   (orbital-major, flavour inner).
* H = Hden - g * Hpair, contact pseudopotential V0 = 1 (ps_pot = [1.0]),
  Hden  = sum U[m1,m2,m3] d_{f1 f4} d_{f2 f3} c+_{o1} c+_{o2} c_{o3} c_{o4},
  Hpair = sum U[m1,m2,m3] W_{f1 f2} W'_{f3 f4} c+_{o1} c+_{o2} c_{o3} c_{o4},
  with the one-sided pair matrix W[1,3] = W[2,4] = 1 (do NOT antisymmetrise).
* U[m1,m2,m3] = sum_l V_l (2nm-2l+1) 3j(s,s,nm-l; m1,m2,-m1-m2) 3j(s,s,nm-l; m4,m3,-m3-m4).

Operators are stored as an `Op`: constant, one-body {(a,b): c+_a c_b} and two-body
{(a,b,c,d): c+_a c+_b c_c c_d} canonicalised to a<b, c<d (normal ordered, sign absorbed).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from functools import lru_cache
from math import factorial, sqrt
import itertools
import numpy as np

NF = 4


# --------------------------------------------------------------------------- Wigner 3j
def _f(n: int) -> int:
    return factorial(n)


@lru_cache(maxsize=None)
def wigner3j_2(j1: int, j2: int, j3: int, m1: int, m2: int, m3: int) -> float:
    """Wigner 3j symbol with all arguments given as TWICE their value (integers)."""
    if m1 + m2 + m3 != 0:
        return 0.0
    if any(abs(m) > j for m, j in ((m1, j1), (m2, j2), (m3, j3))):
        return 0.0
    if any((j - m) % 2 for m, j in ((m1, j1), (m2, j2), (m3, j3))):
        return 0.0
    if j3 > j1 + j2 or j3 < abs(j1 - j2) or (j1 + j2 + j3) % 2:
        return 0.0
    a = (j1 + j2 - j3) // 2
    b = (j1 - j2 + j3) // 2
    c = (-j1 + j2 + j3) // 2
    d = (j1 + j2 + j3) // 2 + 1
    tri = Fraction(_f(a) * _f(b) * _f(c), _f(d))
    pre = tri * _f((j1 + m1) // 2) * _f((j1 - m1) // 2) * _f((j2 + m2) // 2) * \
        _f((j2 - m2) // 2) * _f((j3 + m3) // 2) * _f((j3 - m3) // 2)
    kmin = max(0, (j2 - j3 - m1) // 2, (j1 - j3 + m2) // 2)
    kmax = min(a, (j1 - m1) // 2, (j2 + m2) // 2)
    tot = Fraction(0)
    for k in range(kmin, kmax + 1):
        den = _f(k) * _f(a - k) * _f((j1 - m1) // 2 - k) * _f((j2 + m2) // 2 - k) * \
            _f((j3 - j2 + m1) // 2 + k) * _f((j3 - j1 - m2) // 2 + k)
        tot += Fraction((-1) ** k, den)
    sign = -1 if ((j1 - j2 - m3) // 2) % 2 else 1
    return sign * sqrt(float(pre)) * float(tot) if tot != 0 else 0.0


def interaction_matrix(nm: int, ps_pot=(1.0,)) -> np.ndarray:
    """FuzzifiED GetIntMatrix: U[m1,m2,m3] (0-based m), m4 = m1+m2-m3."""
    U = np.zeros((nm, nm, nm))
    s2 = nm - 1                      # 2s
    for m1, m2, m3 in itertools.product(range(nm), repeat=3):
        m4 = m1 + m2 - m3
        if not 0 <= m4 < nm:
            continue
        r = [2 * m - s2 for m in (m1, m2, m3, m4)]          # 2*m_r
        for l, v in enumerate(ps_pot, start=1):
            J2 = 2 * (nm - l)
            if abs(r[0] + r[1]) > J2 or abs(r[2] + r[3]) > J2:
                break
            U[m1, m2, m3] += v * (2 * nm - 2 * l + 1) * \
                wigner3j_2(s2, s2, J2, r[0], r[1], -r[0] - r[1]) * \
                wigner3j_2(s2, s2, J2, r[3], r[2], -r[2] - r[3])
    return U


# --------------------------------------------------------------------------- operators
@dataclass
class Op:
    const: float = 0.0
    one: dict = field(default_factory=dict)
    two: dict = field(default_factory=dict)

    def add_two(self, a, b, c, d, v):
        """add v * c+_a c+_b c_c c_d (any order)."""
        if a == b or c == d or v == 0:
            return
        s = 1
        if a > b:
            a, b, s = b, a, -s
        if c > d:
            c, d, s = d, c, -s
        k = (a, b, c, d)
        self.two[k] = self.two.get(k, 0.0) + s * v

    def add_one(self, a, b, v):
        if v != 0:
            self.one[(a, b)] = self.one.get((a, b), 0.0) + v

    def scaled(self, x):
        return Op(self.const * x, {k: v * x for k, v in self.one.items()},
                  {k: v * x for k, v in self.two.items()})

    def __add__(self, o):
        r = Op(self.const + o.const, dict(self.one), dict(self.two))
        for k, v in o.one.items():
            r.one[k] = r.one.get(k, 0.0) + v
        for k, v in o.two.items():
            r.two[k] = r.two.get(k, 0.0) + v
        return r

    def __sub__(self, o):
        return self + o.scaled(-1.0)

    def pruned(self, tol=1e-14):
        return Op(self.const, {k: v for k, v in self.one.items() if abs(v) > tol},
                  {k: v for k, v in self.two.items() if abs(v) > tol})


def orb(m: int, f: int) -> int:
    """0-based m and 0-based flavour f."""
    return NF * m + f


def density_interaction(nm, ps_pot=(1.0,)) -> Op:
    U = interaction_matrix(nm, ps_pot)
    op = Op()
    for m1, m2, m3 in itertools.product(range(nm), repeat=3):
        m4 = m1 + m2 - m3
        if not 0 <= m4 < nm or abs(U[m1, m2, m3]) < 1e-15:
            continue
        for f1, f2 in itertools.product(range(NF), repeat=2):
            # d_{f1 f4} d_{f2 f3}: f4 = f1, f3 = f2
            op.add_two(orb(m1, f1), orb(m2, f2), orb(m3, f2), orb(m4, f1), U[m1, m2, m3])
    return op.pruned()


PAIR_MATRIX = np.zeros((NF, NF))
PAIR_MATRIX[0, 2] = PAIR_MATRIX[1, 3] = 1.0      # one-sided, flavours (1,3) and (2,4)


def pair_interaction(nm, ps_pot=(1.0,), W=PAIR_MATRIX) -> Op:
    U = interaction_matrix(nm, ps_pot)
    Wb = W.T.conj()
    op = Op()
    for m1, m2, m3 in itertools.product(range(nm), repeat=3):
        m4 = m1 + m2 - m3
        if not 0 <= m4 < nm or abs(U[m1, m2, m3]) < 1e-15:
            continue
        for f1, f2, f3, f4 in itertools.product(range(NF), repeat=4):
            v = W[f1, f2] * Wb[f3, f4]
            if v != 0:
                op.add_two(orb(m1, f1), orb(m2, f2), orb(m3, f3), orb(m4, f4), v * U[m1, m2, m3])
    return op.pruned()


def hamiltonian(nm, g, ps_pot=(1.0,)) -> Op:
    return (density_interaction(nm, ps_pot) - pair_interaction(nm, ps_pot).scaled(g)).pruned()


def one_body(nm, matrix_full) -> dict:
    """sum_{a,b} M_ab c+_a c_b as dict, M given on all 4N spin-orbitals."""
    M = np.asarray(matrix_full)
    return {(a, b): M[a, b] for a, b in zip(*np.nonzero(np.abs(M) > 1e-15))}


def square_sum(nm, generators) -> Op:
    """sum_k G_k G_k for one-body generators G_k = sum M^k_ab c+_a c_b (Hermitian, real or complex).
    G G = sum A_ab B_cd (d_bc c+_a c_d + c+_a c+_c c_d c_b)."""
    acc = Op()              # complex accumulation with canonical keys
    for M in generators:
        nz = list(zip(*np.nonzero(np.abs(M) > 1e-15)))
        for (a, b) in nz:
            for (c, d) in nz:
                v = complex(M[a, b] * M[c, d])
                if b == c:
                    acc.add_one(a, d, v)
                acc.add_two(a, c, d, b, v)
    op = Op()
    for k, v in acc.one.items():
        if abs(v.imag) > 1e-12:
            raise ValueError(f"complex one-body coefficient {k}: {v}")
        op.add_one(*k, v.real)
    for k, v in acc.two.items():
        if abs(v.imag) > 1e-12:
            raise ValueError(f"complex two-body coefficient {k}: {v}")
        op.add_two(*k, v.real)
    return op.pruned()


def lift_flavour(nm, T):
    """4x4 flavour matrix -> one-body matrix on all spin-orbitals (diagonal in m)."""
    M = np.zeros((NF * nm, NF * nm), dtype=complex)
    for m in range(nm):
        M[NF * m:NF * m + NF, NF * m:NF * m + NF] = T
    return M


def sp4_generators():
    """Orthonormal Hermitian basis (tr T_a T_b = delta/2) of sp(4) for the symplectic form J
    of the pair matrix: J = W - W^T.  T^T J + J T = 0."""
    J = PAIR_MATRIX - PAIR_MATRIX.T
    basis = []
    for i in range(NF):
        for j in range(NF):
            E = np.zeros((NF, NF), complex)
            if i == j:
                E[i, i] = 1
                basis.append(E)
            elif i < j:
                E[i, j] = E[j, i] = 1
                basis.append(E.copy())
                E = np.zeros((NF, NF), complex)
                E[i, j], E[j, i] = -1j, 1j
                basis.append(E)
    A = np.array([(B.T @ J + J @ B).ravel() for B in basis]).T
    A = np.vstack([A.real, A.imag])
    _, sv, vt = np.linalg.svd(A)
    null = vt[np.sum(sv > 1e-10):]
    gens = [sum(c * B for c, B in zip(vec, basis)) for vec in null]
    # Gram-Schmidt with tr(XY)
    out = []
    for G in gens:
        for H in out:
            G = G - np.trace(H @ G).real / np.trace(H @ H).real * H
        n = np.sqrt(np.trace(G @ G).real * 2)
        out.append(G / n)
    if len(out) != 10:
        raise RuntimeError(f"sp(4) has dimension {len(out)}, expected 10")
    return out


def casimir_sp4(nm) -> Op:
    """SO(5)=Sp(4) quadratic Casimir normalised to spinor 5/4, vector 2, symmetric tensor 5."""
    gens = sp4_generators()
    one = sum(T @ T for T in gens)
    c = one[0, 0].real
    if not np.allclose(one, c * np.eye(NF)):
        raise RuntimeError("Casimir not proportional to identity")
    scale = 1.25 / c
    return square_sum(nm, [lift_flavour(nm, T) for T in gens]).scaled(scale)


def su2_segment_square(nm, flavours=(1, 3)) -> Op:
    """S^2 of the SU(2) acting on two flavours (0-based), e.g. B=(1,3) for flavours 2,4."""
    a, b = flavours
    mats = []
    for s in (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])):
        T = np.zeros((NF, NF), complex)
        T[np.ix_([a, b], [a, b])] = s / 2
        mats.append(lift_flavour(nm, T))
    return square_sum(nm, mats)


def l_squared(nm) -> Op:
    """L^2 = L- L+ + Lz^2 + Lz with standard orbital phases (L+ coefficients positive)."""
    s2 = nm - 1
    Lz = np.zeros((NF * nm, NF * nm))
    Lp = np.zeros((NF * nm, NF * nm))
    for m in range(nm):
        mr2 = 2 * m - s2
        for f in range(NF):
            Lz[orb(m, f), orb(m, f)] = mr2 / 2
            if m + 1 < nm:
                Lp[orb(m + 1, f), orb(m, f)] = 0.5 * sqrt(s2 * (s2 + 2) - mr2 * (mr2 + 2))
    Lx = (Lp + Lp.T) / 2
    Ly = (Lp - Lp.T) / (2j)
    return square_sum(nm, [Lx.astype(complex), Ly, Lz.astype(complex)])


def two_lz(nm):
    """2*Lz of every spin-orbital."""
    return np.array([2 * (o // NF) - (nm - 1) for o in range(NF * nm)])


def charges(nm):
    """(Ne, 2Lz, Q13, Q24) per spin-orbital."""
    f = np.arange(NF * nm) % NF
    return (np.ones(NF * nm, int), two_lz(nm),
            np.select([f == 0, f == 2], [1, -1], 0), np.select([f == 1, f == 3], [1, -1], 0))
