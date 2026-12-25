"""Numerical checks of the zonal SO(5) CG factors of 01_derivation_SEALED.md.

Route A: I_XYZ = int P_X P_Y P_Z dmu on S^4 (Gegenbauer C^{3/2}, Gauss-Jacobi quadrature).
Route B: explicit symmetric-traceless tensor reps of so(5); two-body Casimir projector on X(x)Y;
         c = |P_Z (e_X (x) e_Y)|, check c^2 = d_Z I_XYZ.
Route C: unit-normalised invariant tensor from the natural index contraction; check t_000 = +sqrt(I).
Run: python cg_check.py  -> writes cg_table.csv next to this file; exits non-zero on any failure.
"""
import itertools, math, sys, pathlib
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


basis, zonal, gens = {}, {}, {}
for l in (0, 1, 2, 4):
    basis[l], zonal[l] = sym_traceless_basis(l)
    gens[l] = rep_gens(l, basis[l])
    # SO(4) invariance of the zonal vector (generators not touching AX)
    for (a, b), g in zip(itertools.combinations(range(n), 2), gens[l]):
        if AX not in (a, b):
            assert np.linalg.norm(g @ (basis[l].T @ zonal[l])) < 1e-10


def route_B(lx, ly, lz):
    Dx, Dy = dim[lx], dim[ly]
    cas = np.zeros((Dx * Dy, Dx * Dy))
    for gx, gy in zip(gens[lx], gens[ly]):
        g = np.kron(gx, np.eye(Dy)) + np.kron(np.eye(Dx), gy)
        cas -= 0.5 * g @ g
    ev, U = np.linalg.eigh(cas)
    keep = np.abs(ev - C2(lz)) < 1e-7
    mult = int(keep.sum())
    assert mult == dim[lz], f"Casimir {C2(lz)} in {lx}x{ly} has dimension {mult}, not d_Z={dim[lz]}"
    v = np.kron(basis[lx].T @ zonal[lx], basis[ly].T @ zonal[ly])
    return float(np.linalg.norm(U[:, keep].T @ v))


CONTRACT = {  # natural contraction patterns (unique for traceless tensors)
    (1, 1, 2): 'i,j,ij->', (1, 1, 0): 'i,i,->', (2, 2, 2): 'ij,jk,ki->', (2, 2, 0): 'ij,ij,->',
    (2, 2, 4): 'ij,kl,ijkl->', (4, 4, 2): 'ijkm,ijkn,mn->', (4, 4, 0): 'ijkl,ijkl,->', (4, 4, 4): 'ijkl,ijmn,klmn->',
    (0, 0, 0): ',,->',
}


def route_C(lx, ly, lz):
    pat = CONTRACT[(lx, ly, lz)]
    Bx = [as_tensor(basis[lx][:, a], lx) for a in range(dim[lx])]
    By = [as_tensor(basis[ly][:, a], ly) for a in range(dim[ly])]
    Bz = [as_tensor(basis[lz][:, a], lz) for a in range(dim[lz])]
    # full invariant tensor norm via stacked einsum
    sx = np.stack(Bx); sy = np.stack(By); sz = np.stack(Bz)
    ins, out = pat.split('->')
    a, b, c = ins.split(',')
    t = np.einsum(f'X{a},Y{b},Z{c}->XYZ', sx, sy, sz)
    nrm = np.linalg.norm(t)
    t0 = np.einsum(pat, as_tensor(zonal[lx], lx), as_tensor(zonal[ly], ly), as_tensor(zonal[lz], lz))
    return float(t0 / nrm)


rows, ok = [], True
for (lx, ly, lz) in [(1, 1, 0), (1, 1, 2), (2, 2, 0), (2, 2, 2), (2, 2, 4), (4, 4, 0), (4, 4, 2), (4, 4, 4)]:
    I = I_gegen(lx, ly, lz)
    cA = math.sqrt(dim[lz] * I)
    cB = route_B(lx, ly, lz)
    tC = route_C(lx, ly, lz)
    errB = abs(cA - cB); errC = tC - math.sqrt(I)
    fac = 1 / (math.sqrt(I) * (dim[lx] * dim[ly] * dim[lz]) ** 0.25)   # lambda_boot = r * fac
    good = errB < 1e-10 and abs(errC) < 1e-10
    ok &= good
    rows.append((lx, ly, lz, I, cA, cB, tC, fac, good))
    print(f"({lx},{ly},{lz})  I={I:.12f}  c_iso={cA:.12f}  casimir={cB:.12f}  t000={tC:+.12f}  "
          f"boot_factor={fac:.12f}  {'PASS' if good else 'FAIL'}")

# known constants (checked after sealing)
c112 = math.sqrt(14 * I_gegen(1, 1, 2))
print("phi phi T: 1/c(1,1->2) =", 1 / c112, " vs sqrt5/2 =", math.sqrt(5) / 2)
eT = basis[2] @ (basis[2].T @ zonal[2]); eT = as_tensor(zonal[2], 2)
print("zonal T tensor diag:", np.round(np.diag(eT) * math.sqrt(20), 12), "(expect -1,4,-1,-1,-1)")
print("tr(G^3) =", np.trace(eT @ eT @ eT), " vs 3/sqrt20 =", 3 / math.sqrt(20))
out = pathlib.Path(__file__).with_name('cg_table.csv')
with open(out, 'w') as f:
    f.write('lX,lY,lZ,I_XYZ,c_iso_gegenbauer,c_iso_casimir,t000_contraction,boot_factor,pass\n')
    for r in rows:
        f.write(','.join(str(x) for x in r) + '\n')
print('ALL_PASS' if ok else 'FAILURES')
if not ok:
    sys.exit(1)
