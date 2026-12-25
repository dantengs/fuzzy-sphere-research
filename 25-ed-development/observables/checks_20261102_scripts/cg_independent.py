"""Independent SO(5) Clebsch-Gordan check for the s0_s0 (SO(4)-singlet, 'zonal') components.

Built from scratch: SO(5) generators on R^5, symmetric traceless rank-k tensors (k = 0..4 -> 1,5,14,30,55),
SO(4) = rotations of coordinates 0..3.  For a multiplicity-one coupling X (x) O -> Z the s0_s0 factor is
  cg = || Pi_Z ( xhat (x) ohat ) ||,
xhat, ohat the unit SO(4)-invariant vectors of X and O and Pi_Z the projector on the Z isotypic subspace
(Casimir eigenspace, C2 normalised so that C2(5) = 2).  Compared with cg_factors.json.
"""
import itertools, json, math, sys
import numpy as np

n = 5
L = []                                     # so(5) generators on R^5
for i in range(n):
    for j in range(i + 1, n):
        g = np.zeros((n, n)); g[i, j] = 1; g[j, i] = -1; L.append(((i, j), g))


def sym_traceless_basis(k):
    """Orthonormal basis (columns, in (R^5)^{(x)k}) of the symmetric traceless rank-k tensors."""
    if k == 0:
        return np.ones((1, 1))
    dim = n ** k
    S = np.zeros((dim, dim))
    perms = list(itertools.permutations(range(k)))
    idx = list(itertools.product(range(n), repeat=k))
    pos = {t: a for a, t in enumerate(idx)}
    for a, t in enumerate(idx):
        for p in perms:
            S[pos[tuple(t[q] for q in p)], a] += 1 / len(perms)
    w, v = np.linalg.eigh(S); Sym = v[:, w > 0.5]
    if k == 1:
        return Sym
    # trace map on the first two indices (enough for symmetric tensors)
    T = np.zeros((n ** (k - 2), dim))
    rest = list(itertools.product(range(n), repeat=k - 2))
    rpos = {t: a for a, t in enumerate(rest)}
    for t in rest:
        for i in range(n):
            T[rpos[t], pos[(i, i) + t]] += 1
    M = T @ Sym
    _, s, vt = np.linalg.svd(M)
    null = vt[(s > 1e-10).sum():].T
    return Sym @ null


def rep(k):
    B = sym_traceless_basis(k)
    gens = []
    for (ij, g) in L:
        if k == 0:
            G = np.zeros((1, 1))
        else:
            G = np.zeros((n ** k, n ** k))
            for f in range(k):
                G += np.kron(np.kron(np.eye(n ** f), g), np.eye(n ** (k - f - 1)))
        gens.append((ij, B.T @ G @ B))
    return B, gens


def casimir(gens):
    return -0.5 * sum(G @ G for _, G in gens)


def zonal(B, gens, k):
    """unit SO(4)-invariant vector (rotations among coordinates 0..3), sign: positive e4^k component."""
    so4 = [G for (i, j), G in gens if i < 4 and j < 4]
    if not so4:
        return np.ones(1)
    A = np.vstack(so4)
    _, s, vt = np.linalg.svd(A)
    null = vt[(s > 1e-10).sum():]
    assert null.shape[0] == 1, f"SO(4) singlet not unique for k={k}"
    z = null[0]
    full = B @ z
    e4 = np.zeros(n ** k); e4[np.ravel_multi_index((4,) * k, (n,) * k)] = 1
    return z * np.sign(full @ e4)


REP_K = {"1": 0, "5": 1, "14": 2, "30": 3, "55": 4}
C2 = {"1": 0, "5": 2, "10": 3, "14": 5, "35": 6, "35p": 8, "30": 9, "81": 10, "55": 14}
R = {}
for name, k in REP_K.items():
    B, gens = rep(k)
    c = casimir(gens)
    assert np.allclose(c, C2[name] * np.eye(c.shape[0]), atol=1e-10), (name, np.diag(c)[:3])
    R[name] = (gens, zonal(B, gens, k))
    print(f"rep {name:3s}: dim {B.shape[1]:3d}, C2 {C2[name]} verified")

table = json.load(open(sys.argv[1], encoding="utf-8"))["factors"]
worst = 0.0; n_cmp = 0; rows = []
for key, v in sorted(table.items()):
    X, O, Z, sec = key.split("|")
    if sec != "s0_s0" or not all(r in REP_K for r in (X, O, Z)):
        continue
    gx, x = R[X]; go, o = R[O]
    dx, do = len(x), len(o)
    gens = [(ij, np.kron(Gx, np.eye(do)) + np.kron(np.eye(dx), Go)) for (ij, Gx), (_, Go) in zip(gx, go)]
    c = casimir(gens)
    w, vecs = np.linalg.eigh(c)
    sel = np.abs(w - C2[Z]) < 1e-8
    dimZ = {"1": 1, "5": 5, "14": 14, "30": 30, "55": 55}[Z]
    mult = sel.sum() / dimZ
    xo = np.kron(x, o)
    cg = float(np.linalg.norm(vecs[:, sel].T @ xo)) if sel.any() else 0.0
    status = v["status"]; ref = v.get("factor")
    if mult not in (0, 1):
        rows.append((key, status, ref, None, f"multiplicity {mult}")); continue
    if status in ("supported", "component_zero", "representation_forbidden"):
        refv = 0.0 if status in ("representation_forbidden", "component_zero") else float(ref)
        d = abs(cg - refv); worst = max(worst, d); n_cmp += 1
        rows.append((key, status, refv, cg, f"{d:.1e}"))
for r in rows:
    print("%-16s %-26s table=%-22s independent=%-22s diff=%s" % r)
print(f"compared {n_cmp} s0_s0 entries (reps 1,5,14,30,55); max |diff| = {worst:.2e}")
