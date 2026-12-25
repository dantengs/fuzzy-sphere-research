"""Verbatim basis builder from ../t4_ope_fs_20261109/cg_check.py (lines up to the basis loop)."""
import itertools, math
import numpy as np
from scipy.special import eval_gegenbauer, roots_jacobi
n = 5
AX = 1  # zonal axis index (0-based) = Gamma_2 axis of G = diag(-1,4,-1,-1,-1)/sqrt20
dim = {0: 1, 1: 5, 2: 14, 3: 30, 4: 55}
C2 = lambda l: l * (l + 3) / 2


def I_gegen(l1, l2, l3):
    x, w = roots_jacobi(40, 1.0, 1.0)          # weight (1-x)(1+x), exact for degree <= 79
    P = lambda l: eval_gegenbauer(l, 1.5, x) / eval_gegenbauer(l, 1.5, 1.0)
    return float(np.sum(w * P(l1) * P(l2) * P(l3)) / np.sum(w))


# ---------- explicit tensor representations ----------
L = []
for a, b in itertools.combinations(range(n), 2):
    m = np.zeros((n, n)); m[a, b] = 1; m[b, a] = -1; L.append(m)


def gen_on_tensors(l):
    """so(5) generators on V^{(x)l} (dense, 5^l)."""
    out = []
    for m in L:
        G = np.zeros((n ** l, n ** l))
        for k in range(l):
            G += np.kron(np.kron(np.eye(n ** k), m), np.eye(n ** (l - k - 1)))
        out.append(G)
    return out


def sym_traceless_basis(l):
    """Orthonormal basis (columns) of the rank-l symmetric traceless subspace, and the zonal unit vector."""
    if l == 0:
        return np.ones((1, 1)), np.ones(1)
    # orthonormal basis of Sym^l
    cols = []
    for ms in itertools.combinations_with_replacement(range(n), l):
        v = np.zeros(n ** l)
        for p in set(itertools.permutations(ms)):
            v[np.ravel_multi_index(p, (n,) * l)] = 1
        cols.append(v / np.linalg.norm(v))
    S = np.array(cols).T
    gens = gen_on_tensors(l)
    Cas = -0.5 * sum(S.T @ g @ g @ S for g in gens)
    ev, U = np.linalg.eigh((Cas + Cas.T) / 2)
    keep = np.abs(ev - C2(l)) < 1e-8
    B = S @ U[:, keep]
    assert B.shape[1] == dim[l], (l, B.shape)
    e = np.zeros(n); e[AX] = 1
    z = e
    for _ in range(l - 1):
        z = np.kron(z, e)
    zon = B @ (B.T @ z); zon /= np.linalg.norm(zon)          # natural orientation: + projection of e^{(x)l}
    return B, zon


def rep_gens(l, B):
    if l == 0:
        return [np.zeros((1, 1)) for _ in L]
    return [B.T @ g @ B for g in gen_on_tensors(l)]


def as_tensor(v, l):
    return v.reshape((n,) * l) if l else v.reshape(())


