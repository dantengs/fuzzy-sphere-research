"""Independent derivation of SO(5) {v,s,t} crossing equations in the FS 'iso' convention.

Convention U (= FS lambda_iso with the exchanged operator as output):
  <X_a Y_b O_e> = lambda^U_{XYO} * C^{XY->r}_{ab,e} * (standard conformal structure)
  C real, unitary: sum_ab C_{ab,e} C_{ab,e'} = delta_{ee'};  orthonormal real bases for every irrep,
  two-point functions <O_e O_e'> = delta_{ee'}.
Reference bases: v = e_i; t = orthonormal symmetric traceless matrices T^a (tr T^a T^b = delta);
A(10) = orthonormal antisymmetric matrices.
Natural signs: C^{vv->1} ~ +delta, C^{vv->14}_{ij,a} ~ +T^a_ij, C^{vv->10} ~ +A^a_ij,
C^{vt->5}_{i a, j} ~ +T^a_ij, C^{tt->1} ~ +delta, C^{tt->14}_{ab,c} ~ +tr(T^a T^b T^c),
C^{tt->10}_{ab,c} ~ +tr(A^c [T^a, T^b]),  C^{sx->x} = +delta.
"""
import itertools
import numpy as np

N = 5


def gens():
    G = []
    for i, j in itertools.combinations(range(N), 2):
        L = np.zeros((N, N)); L[i, j] = 1; L[j, i] = -1; G.append(L)
    return G


GEN = gens()


def sym_traceless_basis():
    B = []
    for i in range(N):
        for j in range(i + 1, N):
            M = np.zeros((N, N)); M[i, j] = M[j, i] = 1 / np.sqrt(2); B.append(M)
    # diagonal traceless: orthonormal via Gram-Schmidt of e_ii - e_NN
    D = []
    for k in range(N - 1):
        M = np.zeros((N, N)); M[k, k] = 1; M[N - 1, N - 1] = -1; D.append(M)
    Q = []
    for M in D:
        for q in Q:
            M = M - np.sum(M * q) * q
        Q.append(M / np.sqrt(np.sum(M * M)))
    return B + Q


def antisym_basis():
    B = []
    for i, j in itertools.combinations(range(N), 2):
        M = np.zeros((N, N)); M[i, j] = 1 / np.sqrt(2); M[j, i] = -1 / np.sqrt(2); B.append(M)
    return B


TB = sym_traceless_basis()
AB = antisym_basis()


def rep_mats(basis):
    return [np.array([[np.sum(b1 * (L @ b2 - b2 @ L)) for b2 in basis] for b1 in basis]) for L in GEN]


RHO = {'v': GEN, 's': [np.zeros((1, 1)) for _ in GEN], 't': rep_mats(TB), 'A10': rep_mats(AB)}
DIM = {'v': 5, 's': 1, 't': 14}


def prod_rep(r1, r2):
    d1, d2 = RHO[r1][0].shape[0], RHO[r2][0].shape[0]
    return [np.kron(a, np.eye(d2)) + np.kron(np.eye(d1), b) for a, b in zip(RHO[r1], RHO[r2])]


def casimir(mats):
    return -sum(m @ m for m in mats)


def intertwiner(r1, r2, rmats):
    """C (d1*d2 x dr) with rho12 C = C rho_r ; returns orthonormal-unitary normalised solutions."""
    P = prod_rep(r1, r2)
    d12 = P[0].shape[0]; dr = rmats[0].shape[0]
    eqs = []
    for A, B in zip(P, rmats):
        # vec(A C - C B) = (I x A - B^T x I) vec(C)   (column-major vec)
        eqs.append(np.kron(np.eye(dr), A) - np.kron(B.T, np.eye(d12)))
    G = sum(e.T @ e for e in eqs)
    w, V = np.linalg.eigh(G)
    null = V[:, w < 1e-9 * max(1.0, w.max())].T
    sols = [n.reshape((dr, d12)).T for n in null]
    return sols


def unitary(C):
    # sum_ab C_ab,e C_ab,e' = delta : scale so that column norms are 1 (Schur => proportional to identity)
    g = C.T @ C
    k = g[0, 0]
    assert np.allclose(g, k * np.eye(g.shape[0]), atol=1e-10), "not proportional to identity"
    return C / np.sqrt(k)


def fix_sign(C, ref):
    s = np.sum(C * ref)
    assert abs(s) > 1e-8, "reference orthogonal"
    return C * np.sign(s)


def build_cg():
    """Return dict CG[(x,y,rep)] = array (dx, dy, dr) for canonical ordered pairs, plus rep dims."""
    CG = {}
    T = np.array(TB)            # (14,5,5)
    A = np.array(AB)            # (10,5,5)
    one = [np.zeros((1, 1)) for _ in GEN]
    # v v
    C = unitary(intertwiner('v', 'v', one)[0]); C = fix_sign(C, np.eye(5).reshape(25, 1))
    CG[('v', 'v', '1')] = C.reshape(5, 5, 1)
    C = unitary(intertwiner('v', 'v', RHO['t'])[0]); ref = np.transpose(T, (1, 2, 0)).reshape(25, 14)
    CG[('v', 'v', '14')] = fix_sign(C, ref).reshape(5, 5, 14)
    C = unitary(intertwiner('v', 'v', RHO['A10'])[0]); ref = np.transpose(A, (1, 2, 0)).reshape(25, 10)
    CG[('v', 'v', '10')] = fix_sign(C, ref).reshape(5, 5, 10)
    # s x
    CG[('s', 's', '1')] = np.ones((1, 1, 1))
    CG[('s', 'v', '5')] = np.eye(5).reshape(1, 5, 5)
    CG[('s', 't', '14')] = np.eye(14).reshape(1, 14, 14)
    # t t
    C = unitary(intertwiner('t', 't', one)[0]); CG[('t', 't', '1')] = fix_sign(C, np.eye(14).reshape(196, 1)).reshape(14, 14, 1)
    d = np.einsum('aij,bjk,cki->abc', T, T, T)
    sols = intertwiner('t', 't', RHO['t'])
    assert len(sols) == 1
    CG[('t', 't', '14')] = fix_sign(unitary(sols[0]), d.reshape(196, 14)).reshape(14, 14, 14)
    f = np.einsum('cij,ajk,bki->abc', A, T, T) - np.einsum('cij,bjk,aki->abc', A, T, T)
    sols = intertwiner('t', 't', RHO['A10'])
    assert len(sols) == 1
    CG[('t', 't', '10')] = fix_sign(unitary(sols[0]), f.reshape(196, 10)).reshape(14, 14, 10)
    # t v -> 5  (canonical order (t, v) as in autoboot beta[t, v, *]);  C_{a i, j} ~ T^a_ij
    sols = intertwiner('t', 'v', RHO['v'])
    assert len(sols) == 1
    ref = np.transpose(T, (0, 1, 2)).reshape(70, 5)
    CG[('t', 'v', '5')] = fix_sign(unitary(sols[0]), ref).reshape(14, 5, 5)
    # higher irreps from Casimir eigenspaces (basis arbitrary; only projectors enter)
    for (x, y) in [('t', 'v'), ('t', 't')]:
        P = prod_rep(x, y); Cas = casimir(P)
        w, U = np.linalg.eigh(Cas)
        vals = np.unique(np.round(w, 6))
        for val in vals:
            idx = np.where(np.abs(w - val) < 1e-6)[0]
            dimr = len(idx)
            if dimr in (1, 5, 10, 14) and not (x == 't' and y == 't' and dimr == 35):
                continue
            Ub = U[:, idx]
            name = str(dimr)
            if x == 't' and y == 't' and dimr == 35:
                name = '35p'
            CG[(x, y, name)] = Ub.reshape(DIM[x], DIM[y], dimr)
    return CG


def check_cg(CG):
    out = []
    for (x, y, r), C in CG.items():
        dx, dy, dr = C.shape
        M = C.reshape(dx * dy, dr)
        uni = np.abs(M.T @ M - np.eye(dr)).max()
        sym = None
        if x == y:
            sw = np.transpose(C, (1, 0, 2))
            sym = 1 if np.allclose(sw, C) else (-1 if np.allclose(sw, -C) else 0)
        out.append((x, y, r, dr, uni, sym))
    return out


if __name__ == '__main__':
    CG = build_cg()
    for row in check_cg(CG):
        print(row)
