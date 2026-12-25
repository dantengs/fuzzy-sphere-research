"""v0.6.0 (pure blind): SO(5) Clebsch-Gordan factors from group theory (replaces the production per-N rows table).

Setting.  States of a fuzzy-sphere block s{a}_s{b} are the highest-weight states of the SO(4) = SU(2)_A x SU(2)_B irrep
(j_A, j_B) = (a, b) (sector 'half' = (1/2, 1/2)); SO(4) is the stabiliser of axis 5.  The insertion components that act
inside one block are the SO(4)-scalar components
    gamma2  (vector 5 = (1,0))      O_0 = e_5
    tensorG (tensor 14 = (2,0))     O_0 = t0 = (5 e5 e5^T - 1)/sqrt(20)      (orientation: +t0, see below)
    singlet (1)                     O_0 = 1
Wigner-Eckart with unitary CG:  <Z s|O_0|X s> = lambda_iso * C(X s ; O 0 | Z s).  Because SO(5) > SO(4) is
multiplicity free and O_0 is an SO(4) scalar, C is the isoscalar factor; it does not depend on the state inside the
SO(4) multiplet nor on the spin l of the insertion.

Construction (numerical, exact to ~1e-12).  Irrep (l1, l2) is realised in polynomials of two vectors x, y in C^5 of
bidegree (l1, l2) with the Fischer inner product (so the generators L_ab = x_a d_b - x_b d_a + (y) are real
antisymmetric): cyclic span of the highest-weight polynomial z1^(l1-l2) (z1 w2 - z2 w1)^l2, z1 = x1 + i x2,
z2 = x3 + i x4 (w: same with y); its dimension is checked against the Weyl formula.  In X (x) O the vectors with the
SO(4) highest-weight labels of s form V_s; inside V_s the eigenspace of the Casimir C2 of Z is
one-dimensional when Z occurs once in X (x) O.  Only X and the insertion are built as matrices; Z enters
through its Casimir (formula) and its SO(4) content (Gelfand-Tsetlin); a C2 that does not fix the irrep is never used.  |C| = |<v_Z | x_s (x) o_0>|.

Signed factors (diagonal channels, X = Z as irreps, multiplicity one).  The intertwiner X (x) 14 -> X is fixed to be a
positive multiple of  xi (x) t -> Q(t) xi,  Q(t) = sum_ab t_ab S_ab,  S_ab = sigma * (-1/2) sum_c {L_ac, L_cb},
with sigma chosen so that Q(t) = +(positive) t on the vector representation.  The signed factor is
sign(<X s|Q(t0)|X s>) |C|.  Convention (fixed before any data were read): the production tensor insertion Q_G is
oriented along +t0, i.e. the T state |T,0> = Q_G|0>/Z_T (Z_T > 0) is the +t0 component.  Reversing this orientation
flips every signed tensor-insertion coefficient and nothing else.  Singlet insertion: C = 1 for X = Z, else
forbidden.  Vector insertion: magnitudes only (a diagonal vector channel is parity forbidden).

Statuses returned for a key (insertion, sector, X_C2, Z_C2):
  [value]                          supported (unique positive magnitude)
  'CG_irrep_ambiguous'             X_C2 or Z_C2 does not fix the SO(5) irrep (e.g. C2 = 15: (4,1) or (3,3))
  'CG_sector_absent'               the SO(4) irrep of the sector is not contained in X or in Z
  'CG_representation_forbidden'    Z does not occur in X (x) O
  'CG_multiplicity'                Z occurs more than once in X (x) O (isoscalar factor not unique)
  'CG_component_zero'              Z occurs once but the isoscalar factor of this sector vanishes (|C| < 1e-10)
"""
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, sqrt
import numpy as np
from .so5 import types

PAIRS = [(a, b) for a in range(5) for b in range(a + 1, 5)]
INS_REP = {"gamma2": (1, 0), "tensorG": (2, 0), "singlet": (0, 0)}
TOL = 1e-9


def sector_spins(sector):
    """'s0_s0' -> (0, 0); 'half' -> (1/2, 1/2); 's1_s2' -> (1, 2)."""
    if sector == "half":
        return (0.5, 0.5)
    a, b = sector.split("_")
    return (float(int(a[1:])), float(int(b[1:])))


def irrep_of_c2(c2):
    """Casimir -> orthogonal-basis highest weight (l1, l2) with l1 >= l2 >= 0 integers, or None if ambiguous."""
    t = types(int(round(float(c2))))
    if len(t) != 1:
        return None
    a, b, _ = t[0]
    return (a + b // 2, b // 2)


def weyl_dim(l):
    a, b = l[0] - l[1], 2 * l[1]
    return (a + 1) * (b + 1) * (a + b + 2) * (2 * a + b + 3) // 6


def casimir2_formula(l):
    return (l[0] * (l[0] + 3) + l[1] * (l[1] + 1)) / 2.0


# ------------------------------------------------------------------ polynomial model
def _monomials(p):
    out = []
    for c in combinations_with_replacement(range(5), p):
        e = [0] * 5
        for i in c:
            e[i] += 1
        out.append(tuple(e))
    return out


@lru_cache(maxsize=None)
def _space(p, q):
    mx, my = _monomials(p), _monomials(q)
    basis = [(a, b) for a in mx for b in my]
    index = {k: i for i, k in enumerate(basis)}
    return basis, index


def _gen_matrices(p, q):
    """Real antisymmetric L_ab (Fischer-orthonormal monomial basis of bidegree (p, q))."""
    basis, index = _space(p, q)
    n = len(basis)
    Ls = []
    for a, b in PAIRS:
        M = np.zeros((n, n))
        for j, (ex, ey) in enumerate(basis):
            for part in (0, 1):
                e = list(ex if part == 0 else ey)
                # x_a d_b
                for (u, v, sgn) in ((a, b, 1.0), (b, a, -1.0)):
                    if e[v] == 0:
                        continue
                    f = list(e); coef = sqrt(f[v] * (f[u] + 1)); f[v] -= 1; f[u] += 1
                    key = (tuple(f), ey) if part == 0 else (ex, tuple(f))
                    M[index[key], j] += sgn * coef
        Ls.append(M)
    return Ls


def _poly_vector(p, q, terms):
    """terms: dict {(ex, ey): coefficient of the monomial x^ex y^ey} -> Fischer-orthonormal coordinates."""
    basis, index = _space(p, q)
    v = np.zeros(len(basis), complex)
    for (ex, ey), c in terms.items():
        nrm = sqrt(np.prod([factorial(k) for k in ex]) * np.prod([factorial(k) for k in ey]))
        v[index[(ex, ey)]] += c * nrm
    return v


def _poly_mul(A, B):
    out = {}
    for (ax, ay), ca in A.items():
        for (bx, by), cb in B.items():
            k = (tuple(i + j for i, j in zip(ax, bx)), tuple(i + j for i, j in zip(ay, by)))
            out[k] = out.get(k, 0) + ca * cb
    return {k: v for k, v in out.items() if v != 0}


def _poly_pow(A, n):
    out = {((0,) * 5, (0,) * 5): 1.0}
    for _ in range(n):
        out = _poly_mul(out, A)
    return out


def _unit(i, part):
    e = [0] * 5; e[i] = 1; z = (0,) * 5
    return (tuple(e), z) if part == 0 else (z, tuple(e))


def _hw_poly(l1, l2):
    z1 = {_unit(0, 0): 1.0, _unit(1, 0): 1j}
    z2 = {_unit(2, 0): 1.0, _unit(3, 0): 1j}
    w1 = {_unit(0, 1): 1.0, _unit(1, 1): 1j}
    w2 = {_unit(2, 1): 1.0, _unit(3, 1): 1j}
    det = _poly_mul(z1, w2)
    for k, v in _poly_mul(z2, w1).items():
        det[k] = det.get(k, 0) - v
    return _poly_mul(_poly_pow(z1, l1 - l2), _poly_pow(det, l2))


def _orth(V, tol=1e-10):
    if V.shape[1] == 0:
        return V
    U, s, _ = np.linalg.svd(V, full_matrices=False)
    return U[:, s > tol * max(1.0, s[0])]


class Irrep:
    """Irrep (l1, l2): generators L[k] (k over PAIRS), anti-Hermitian, in a basis of definite (m_A, m_B)."""

    def __init__(self, l):
        l1, l2 = l
        self.l = (int(l1), int(l2))
        if self.l == (0, 0):
            self.L = [np.zeros((1, 1), complex) for _ in PAIRS]
            self.mA = np.zeros(1); self.mB = np.zeros(1)
            self._poly = None
            self._finish()
            return
        Lp = _gen_matrices(l1, l2)
        v = _poly_vector(l1, l2, _hw_poly(l1, l2))
        B = _orth(v[:, None])
        target = weyl_dim(self.l)
        for _ in range(4 * (l1 + l2) + 8):
            Bn = _orth(np.hstack([B] + [M @ B for M in Lp]))
            if Bn.shape[1] == B.shape[1]:
                break
            B = Bn
            if B.shape[1] > target:
                break
        if B.shape[1] != target:
            raise ValueError(f"irrep {self.l}: cyclic span dim {B.shape[1]} != Weyl dim {target}")
        Ls = [B.conj().T @ M @ B for M in Lp]
        # weight basis: simultaneous eigenbasis of J_A^z, J_B^z
        JAz, JBz = self._jz(Ls)
        w, U = np.linalg.eigh(JAz + np.sqrt(2.0) * JBz)
        self.L = [U.conj().T @ M @ U for M in Ls]
        self.B = B @ U                       # polynomial coordinates of the weight basis
        JAz, JBz = self._jz(self.L)
        self.mA = np.real(np.diag(JAz)); self.mB = np.real(np.diag(JBz))
        if max(np.max(np.abs(JAz - np.diag(self.mA))), np.max(np.abs(JBz - np.diag(self.mB)))) > 1e-8:
            raise ValueError(f"irrep {self.l}: weight basis not diagonal")
        self._finish()

    @staticmethod
    def _gen(Ls, a, b):
        if a == b:
            return 0 * Ls[0]
        return Ls[PAIRS.index((a, b))] if a < b else -Ls[PAIRS.index((b, a))]

    @classmethod
    def _so4(cls, Ls):
        g = lambda a, b: cls._gen(Ls, a, b)
        A = [(g(1, 2) + g(0, 3)) / 2, (g(2, 0) + g(1, 3)) / 2, (g(0, 1) + g(2, 3)) / 2]
        Bv = [(g(1, 2) - g(0, 3)) / 2, (g(2, 0) - g(1, 3)) / 2, (g(0, 1) - g(2, 3)) / 2]
        return A, Bv

    @classmethod
    def _jz(cls, Ls):
        A, Bv = cls._so4(Ls)
        return -1j * A[2], -1j * Bv[2]

    def _finish(self):
        d = self.L[0].shape[0]; self.dim = d
        A, Bv = self._so4(self.L)
        self.JA2 = -sum(x @ x for x in A); self.JB2 = -sum(x @ x for x in Bv)
        self.c2 = float(np.real(np.trace(self.casimir2_op())) / d)

    def g(self, a, b):
        return self._gen(self.L, a, b)

    def casimir2_op(self):
        return -0.5 * sum(M @ M for M in self.L) if self.dim > 1 else np.zeros((1, 1), complex)

    def so4_hw(self, s, tol=1e-8):
        """Unit vector of the SO(4) irrep s = (jA, jB) with weights (jA, jB); None if s is not contained."""
        jA, jB = s
        idx = np.where((np.abs(self.mA - jA) < 1e-8) & (np.abs(self.mB - jB) < 1e-8))[0]
        if idx.size == 0:
            return None
        M = np.vstack([self.JA2[np.ix_(idx, idx)] - jA * (jA + 1) * np.eye(idx.size),
                       self.JB2[np.ix_(idx, idx)] - jB * (jB + 1) * np.eye(idx.size)])
        _, sv, Vh = np.linalg.svd(M)
        sv = np.concatenate([sv, np.zeros(idx.size - sv.size)]) if sv.size < idx.size else sv
        null = Vh.conj().T[:, sv < tol]
        if null.shape[1] == 0:
            return None
        if null.shape[1] > 1:
            raise ValueError(f"irrep {self.l}: SO(4) irrep {s} occurs {null.shape[1]} times (branching must be multiplicity free)")
        v = np.zeros(self.dim, complex); v[idx] = null[:, 0]
        return v


@lru_cache(maxsize=None)
def irrep(l):
    return Irrep(tuple(int(x) for x in l))


def _ins_vector(ins):
    """SO(4)-scalar component O_0 of the insertion irrep, oriented as documented (e5; +t0; 1)."""
    R = irrep(INS_REP[ins])
    if ins == "singlet":
        return R, np.ones(1, complex)
    p = 1 if ins == "gamma2" else 2
    if p == 1:
        poly = {_unit(4, 0): 1.0}
    else:   # 5 x5^2 - r^2
        e5 = [0] * 5; e5[4] = 2
        poly = {(tuple(e5), (0,) * 5): 4.0}
        for i in range(4):
            e = [0] * 5; e[i] = 2
            poly[(tuple(e), (0,) * 5)] = -1.0
    v = _poly_vector(p, 0, poly)
    c = R.B.conj().T @ v                      # coordinates in the irrep weight basis (the polynomial lies in the irrep)
    if abs(np.linalg.norm(R.B @ c) - np.linalg.norm(v)) > 1e-9 * np.linalg.norm(v):
        raise ValueError(f"insertion component of {ins} not inside its irrep")
    return R, c / np.linalg.norm(c)


def _apply(X, O, gX, gO, Mv):
    """(gX (x) 1 + 1 (x) gO) acting on a vector stored as dX x dO matrix."""
    return gX @ Mv + Mv @ gO.T


def _tensor_c2(X, O, V):
    """Matrix of the quadratic Casimir of X (x) O restricted to the columns of V (each column a dX*dO vector)."""
    dX, dO = X.dim, O.dim
    out = []
    for k in range(V.shape[1]):
        M = V[:, k].reshape(dX, dO); c2 = np.zeros_like(M)
        for (a, b) in PAIRS:
            gX, gO = X.g(a, b), O.g(a, b)
            c2 += -0.5 * _apply(X, O, gX, gO, _apply(X, O, gX, gO, M))
        out.append(c2.reshape(-1))
    return V.conj().T @ np.array(out).T


def _vs(X, O, s, tol=1e-8):
    """Orthonormal basis of V_s (SO(4) highest-weight vectors of s) inside X (x) O."""
    jA, jB = s
    pairs = [(i, j) for i in range(X.dim) for j in range(O.dim)
             if abs(X.mA[i] + O.mA[j] - jA) < 1e-8 and abs(X.mB[i] + O.mB[j] - jB) < 1e-8]
    if not pairs:
        return np.zeros((X.dim * O.dim, 0), complex)
    W = np.zeros((X.dim * O.dim, len(pairs)), complex)
    for k, (i, j) in enumerate(pairs):
        W[i * O.dim + j, k] = 1.0
    Ax, Bx = Irrep._so4(X.L); Ao, Bo = Irrep._so4(O.L)
    cols = []
    for k in range(W.shape[1]):
        M = W[:, k].reshape(X.dim, O.dim)
        ja2 = -sum(_apply(X, O, Ax[i], Ao[i], _apply(X, O, Ax[i], Ao[i], M)) for i in range(3))
        jb2 = -sum(_apply(X, O, Bx[i], Bo[i], _apply(X, O, Bx[i], Bo[i], M)) for i in range(3))
        cols.append(np.concatenate([ja2.reshape(-1) - jA * (jA + 1) * M.reshape(-1), jb2.reshape(-1) - jB * (jB + 1) * M.reshape(-1)]))
    A = np.array(cols).T                      # (2 dX dO) x |W|
    A = np.vstack([W.conj().T @ A[:X.dim * O.dim], W.conj().T @ A[X.dim * O.dim:]])
    _, sv, Vh = np.linalg.svd(A)
    sv = np.concatenate([sv, np.zeros(W.shape[1] - sv.size)]) if sv.size < W.shape[1] else sv
    null = Vh.conj().T[:, sv < tol]
    return W @ null


def _sign_Q_vector():
    """sigma such that Q(t) = sigma * (-1/2) sum_c {L_ac, L_cb} t_ab is a positive multiple of t on the vector."""
    V = irrep((1, 0))
    t0 = (5 * np.outer(np.eye(5)[4], np.eye(5)[4]) - np.eye(5)) / np.sqrt(20)
    Q = _Q_unsigned(V, t0)
    e5 = V.B.conj().T @ _poly_vector(1, 0, {_unit(4, 0): 1.0})
    val = float(np.real(e5.conj() @ Q @ e5))
    if abs(val) < 1e-9:
        raise ValueError("Q(t0) vanishes on the vector representation")
    return 1.0 if val > 0 else -1.0


def _Q_unsigned(R, t):
    d = R.dim; Q = np.zeros((d, d), complex)
    for a in range(5):
        for b in range(5):
            if t[a, b] == 0:
                continue
            S = np.zeros((d, d), complex)
            for c in range(5):
                S += R.g(a, c) @ R.g(c, b) + R.g(b, c) @ R.g(c, a)
            Q += t[a, b] * (-0.5) * S
    return Q


def so4_content(l):
    """Gelfand-Tsetlin branching SO(5) (l1, l2) -> SO(4): l1 >= m1 >= l2 >= |m2|, spins ((m1+m2)/2, (m1-m2)/2)."""
    out = set()
    for m1 in range(l[1], l[0] + 1):
        for m2 in range(-l[1], l[1] + 1):
            out.add(((m1 + m2) / 2, (m1 - m2) / 2))
    return out


@lru_cache(maxsize=None)
def isoscalar(ins, s, lX, lZ):
    """Returns (status, |C|, signed C or None, multiplicity).  Z enters only through its Casimir (formula) and its SO(4)
    content (Gelfand-Tsetlin); Z is unambiguous by C2 (callers pass only C2-unambiguous irreps), so C2 alone selects the
    Z component inside V_s."""
    s = (float(s[0]), float(s[1]))
    X = irrep(lX)
    xs = X.so4_hw(s)
    if xs is None or s not in so4_content(lZ):
        return ("CG_sector_absent", None, None, 0)
    if ins == "singlet":
        if tuple(lX) == tuple(lZ):
            return ("supported", 1.0, 1.0, 1)
        return ("CG_representation_forbidden", None, None, 0)
    O, o0 = _ins_vector(ins)
    Vs = _vs(X, O, s)
    if Vs.shape[1] == 0:
        return ("CG_representation_forbidden", None, None, 0)
    C2 = _tensor_c2(X, O, Vs)
    w, U = np.linalg.eigh((C2 + C2.conj().T) / 2)
    sel = np.abs(w - casimir2_formula(lZ)) < 1e-6
    mult = int(sel.sum())
    if mult == 0:
        return ("CG_representation_forbidden", None, None, 0)
    if mult > 1:
        return ("CG_multiplicity", None, None, mult)
    U2 = Vs @ U[:, sel]
    prod = np.kron(xs, o0)
    c = abs(complex(U2[:, 0].conj() @ prod))
    if c < 1e-10:
        return ("CG_component_zero", 0.0, None, 1)
    signed = None
    if ins == "tensorG" and tuple(lX) == tuple(lZ):
        t0 = (5 * np.outer(np.eye(5)[4], np.eye(5)[4]) - np.eye(5)) / np.sqrt(20)
        q = complex(xs.conj() @ (_sign_Q_vector() * _Q_unsigned(X, t0)) @ xs)
        if abs(q) > 1e-9:
            signed = float(np.sign(q.real)) * c
    return ("supported", float(c), signed, 1)


def cg_lookup(ins, sector, X_C2, Z_C2):
    """(status, [|C|] or None, signed or None) for one table key; rank does not enter."""
    lX, lZ = irrep_of_c2(X_C2), irrep_of_c2(Z_C2)
    if lX is None or lZ is None:
        return ("CG_irrep_ambiguous", None, None)
    st, c, sg, _ = isoscalar(ins, sector_spins(sector), lX, lZ)
    return (st, c, sg)


def spin_factor(rank):
    """c_l = sqrt((2l+1)!!/l!) (canonical-I STF extraction; normalization.convention_factors)."""
    l = int(rank)
    return float(np.sqrt(np.prod(np.arange(2 * l + 1, 0, -2, dtype=float)) / np.prod(np.arange(1, l + 1, dtype=float))))


class CGTable:
    """Lazy group-theory CG table with the lookup interface used by ope_exact (key = (ins, sector, rank, X_C2, Z_C2))."""

    def __init__(self):
        self.rows = {}

    def get(self, key):
        ins, sector, rank, xc, zc = key
        k = (ins, sector, int(round(float(xc))), int(round(float(zc))))
        if k not in self.rows:
            self.rows[k] = cg_lookup(*k)
        st, c, sg = self.rows[k]
        return [c] if st == "supported" else st

    def signed(self, key):
        ins, sector, rank, xc, zc = key
        self.get(key)
        k = (ins, sector, int(round(float(xc))), int(round(float(zc))))
        return self.rows[k][2]

    def __getitem__(self, k):
        if k == "__signed__":
            return _SignedView(self)
        raise KeyError(k)

    def table(self):
        import pandas as pd
        out = []
        for (ins, sec, xc, zc), (st, c, sg) in sorted(self.rows.items()):
            out.append(dict(insertion=ins, sector=sec, X_C2=xc, Z_C2=zc, cg_status=st, cg_iso=c, cg_iso_signed=sg,
                            source="so5cg group theory (v0.6.0)"))
        return pd.DataFrame(out)


class _SignedView:
    """`key in cgt["__signed__"]` / `cgt["__signed__"][key]` interface of the former production table."""

    def __init__(self, t):
        self.t = t

    def __contains__(self, key):
        return self.t.signed(key) is not None

    def __getitem__(self, key):
        v = self.t.signed(key)
        if v is None:
            raise KeyError(key)
        return v


class SpinFactors:
    """spin.get((insertion, rank)) -> c_rank (the same canonical-I factor for every insertion)."""

    def get(self, key, default=None):
        return spin_factor(key[1])
