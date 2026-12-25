"""Step 1 of the point-split T4 / T2 insertion (2026-11-09).

Zonal SO(4)-singlet bilinears of two T's (14 x 14 -> R, R = 1, 14, 55), written on the SO(4) blocks of 14:
    14 = (0,0) [zonal Z]  +  (1/2,1/2) [M = (e w + w e)/sqrt2]  +  (1,1) [traceless symmetric on the 4-plane].
For every R the bilinear B_R(M, M') = <R zonal | P_R (M (x) M')> is SO(4) invariant, so on an orthonormal
SO(4)-adapted basis it is  a_c^R * (Frobenius product inside block c), c = 00, hh, 11, and zero across blocks.
Lattice form:  O_R,l = sum_m sum_{alpha beta} B_R[alpha,beta] Phi^alpha_lm^dag Phi^beta_lm, and for SO(4)-singlet
states X, Y (Wigner-Eckart in SO(4)):  <Y|O_R,l|X> = sum_c a_c^R d_c <Phi^{u_c}_l Y | Phi^{u_c}_l X>,
u_c = any unit (complex) vector of block c;  d = (1, 4, 9).

Also: weight vectors u_c of the lattice (flavour Cartans S^z_A = (n1-n3)/2, S^z_B = (n2-n4)/2 of the 4x4 Gamma basis
of src/ope3.jl), and the half-sector CG ratios kappa_X(R) = <X;h|O_R,0|X;h>/<X;0|O_R,0|X;0>.
Three independent routes for a_c (contraction, two-body Casimir projector, and Schur check); all must agree.
Run: python so4_coeffs.py  -> so4_coeffs.json ; exits non-zero on any failure.
"""
import itertools, json, math, pathlib, sys
import numpy as np

n = 5; AX = 1
e = np.zeros(n); e[AX] = 1
perp = [i for i in range(n) if i != AX]
tol = 1e-11
ok = True


def check(cond, msg):
    global ok
    print(('PASS ' if cond else 'FAIL ') + msg)
    ok &= bool(cond)


# ---------------- orthonormal SO(4)-adapted basis of 14 (real) ----------------
def sym(a, b):
    return (np.outer(a, b) + np.outer(b, a)) / 2


Z2 = (5 * np.outer(e, e) - np.eye(n)) / math.sqrt(20)
blocks = {'00': [Z2]}
blocks['hh'] = [math.sqrt(2) * sym(e, np.eye(n)[i]) for i in perp]
B11 = []
for i, j in itertools.combinations_with_replacement(perp, 2):
    if i != j:
        B11.append(math.sqrt(2) * sym(np.eye(n)[i], np.eye(n)[j]))
# diagonal traceless on the 4-plane: 3 orthonormal combos
D = np.zeros((4, n, n))
for k, i in enumerate(perp):
    D[k, i, i] = 1
diag_basis = []
for v in np.linalg.qr(np.array([[1, -1, 0, 0], [1, 1, -2, 0], [1, 1, 1, -3]], float).T)[0].T:
    diag_basis.append(np.einsum('k,kab->ab', v, D))
B11 += diag_basis
blocks['11'] = B11
basis = blocks['00'] + blocks['hh'] + blocks['11']
G = np.array([[np.sum(a * b) for b in basis] for a in basis])
check(np.linalg.norm(G - np.eye(14)) < tol, 'orthonormal SO(4)-adapted basis of 14')
check(all(abs(np.trace(m)) < tol and np.linalg.norm(m - m.T) < tol for m in basis), 'basis symmetric traceless')
slices = {'00': slice(0, 1), 'hh': slice(1, 5), '11': slice(5, 14)}
dims = {'00': 1, 'hh': 4, '11': 9}


# ---------------- zonal tensors of rank 0, 2, 4 ----------------
def sym_traceless_zonal(l):
    """+ (traceless projection of e^{(x)l}), unit Frobenius norm (route of cg_check.py)."""
    if l == 0:
        return np.ones(())
    # traceless projection by subtracting traces: use Casimir eigenspace on Sym^l as in cg_check
    from cg_check_shared import sym_traceless_basis
    B, z = sym_traceless_basis(l)
    return z.reshape((n,) * l)


sys.path.insert(0, str(pathlib.Path(__file__).parent))
# small shared copy of the cg_check.py basis builder (identical code, imported to avoid editing the sealed folder)
Z4 = sym_traceless_zonal(4)
Z2t = sym_traceless_zonal(2)
check(np.linalg.norm(Z2t - Z2) < 1e-12, 'rank-2 zonal tensor = (5ee-1)/sqrt20 (natural orientation)')


def bilinear(R):
    if R == 1:
        return lambda M, P: np.sum(M * P)
    if R == 14:
        return lambda M, P: np.einsum('ab,bc,ca->', M, P, Z2)   # tr(M P Z) ; symmetric in M,P since all symmetric
    if R == 55:
        return lambda M, P: np.einsum('ab,cd,abcd->', M, P, Z4)


coef = {}
for R in (1, 14, 55):
    f = bilinear(R)
    Bm = np.array([[f(a, b) for b in basis] for a in basis])
    Bm = (Bm + Bm.T) / 2
    # block structure
    off = 0.0
    a = {}
    for c1, s1 in slices.items():
        for c2, s2 in slices.items():
            blk = Bm[s1, s2]
            if c1 != c2:
                off = max(off, np.abs(blk).max())
            else:
                sc = np.trace(blk) / blk.shape[0]
                off = max(off, np.abs(blk - sc * np.eye(blk.shape[0])).max())
                a[c1] = sc
    check(off < 1e-12, f'R={R}: bilinear is block-scalar on (00, hh, 11), max deviation {off:.1e}')
    nrm = a['00']
    coef[R] = {c: a[c] / nrm for c in a}
    coef[R]['_raw'] = a
    print(f'   R={R}: a_00 : a_hh : a_11 = 1 : {coef[R]["hh"]:.12f} : {coef[R]["11"]:.12f}   (raw a_00 = {nrm:.12f})')

# ---------------- route B: two-body Casimir on 14 x 14 ----------------
L = []
for i, j in itertools.combinations(range(n), 2):
    m = np.zeros((n, n)); m[i, j] = 1; m[j, i] = -1; L.append(m)
# generator action on symmetric matrices in the orthonormal basis
gen14 = []
for m in L:
    g = np.array([[np.sum(b * (m @ a - a @ m)) for a in basis] for b in basis])   # (m a m^T ... ) infinitesimal: [m, a]
    gen14.append(g)
cas = np.zeros((196, 196))
for g in gen14:
    gg = np.kron(g, np.eye(14)) + np.kron(np.eye(14), g)
    cas -= 0.5 * gg @ gg
ev, U = np.linalg.eigh(cas)
C2 = lambda l: l * (l + 3) / 2
for R, l in ((1, 0), (14, 2), (55, 4)):
    keep = np.abs(ev - C2(l)) < 1e-8
    # the zonal R-vector inside 14x14 is the SO(4)-invariant vector of that eigenspace
    P = U[:, keep] @ U[:, keep].T
    # SO(4)-invariant vectors of 14 x 14: one per block, v_c = sum_{alpha in c} e_alpha (x) e_alpha / sqrt(d_c)
    vs = []
    for c, s in slices.items():
        v = np.zeros((14, 14))
        for k in range(s.start, s.stop):
            v[k, k] = 1
        vs.append(v.reshape(-1) / math.sqrt(dims[c]))
    Vs = np.array(vs).T
    W = Vs.T @ P @ Vs                      # 3x3, rank 1 = |z_R><z_R| restricted to the invariant subspace
    w, u = np.linalg.eigh(W)
    check(abs(w[-1] - 1) < 1e-10 and np.all(np.abs(w[:-1]) < 1e-10) and keep.sum() in (1, 14, 55),
          f'R={R}: Casimir eigenspace dim {keep.sum()}, one SO(4)-invariant vector')
    z = u[:, -1]                           # coefficients on v_c: z_c = a_c sqrt(d_c) (up to overall)
    ratio = {c: z[k] / math.sqrt(dims[c]) / (z[0] / 1.0) for k, c in enumerate(slices)}
    dev = max(abs(ratio[c] - coef[R][c]) for c in slices)
    check(dev < 1e-10, f'R={R}: Casimir route a_c ratios agree with the contraction route ({dev:.1e})')

# ---------------- lattice weight vectors ----------------
tx = np.array([[0, 1], [1, 0]], complex); ty = np.array([[0, -1j], [1j, 0]]); tz = np.array([[1, 0], [0, -1]], complex)
i2 = np.eye(2)
Gam = [np.kron(i2, tx), np.kron(i2, tz), np.kron(tx, ty), np.kron(ty, ty), np.kron(tz, ty)]   # src/ope3.jl _Γ5
check(all(np.linalg.norm(Gam[a] @ Gam[b] + Gam[b] @ Gam[a] - 2 * (a == b) * np.eye(4)) < 1e-14 for a in range(5) for b in range(5)),
      'Clifford algebra of the ope3 Gamma basis')
# flavour f = 2(a-1)+b (kron order): segment A = b=1 -> flavours 1,3 ; segment B = b=2 -> flavours 2,4
SzA = np.diag([0.5, 0, -0.5, 0]).astype(complex); SzB = np.diag([0, 0.5, 0, -0.5]).astype(complex)


def adj5(s):
    """R with [s, Gamma_a] = sum_b R[b,a] Gamma_b."""
    return np.array([[np.trace(Gam[b] @ (s @ Gam[a] - Gam[a] @ s)) / 4 for a in range(5)] for b in range(5)])


RA, RB = adj5(SzA), adj5(SzB)
check(np.linalg.norm(RA @ e) < 1e-14 and np.linalg.norm(RB @ e) < 1e-14, 'zonal axis (Gamma_2) is SO(4) invariant')
# weight vector w in the 4-plane with weights (+1/2, +1/2)
M4 = RA + 2 * RB          # distinct eigenvalue combos
ev, V = np.linalg.eig(M4)
k = int(np.argmin(np.abs(ev - (0.5 + 1.0))))
w = V[:, k]; w = w / np.linalg.norm(w)
check(np.linalg.norm(RA @ w - 0.5 * w) < 1e-12 and np.linalg.norm(RB @ w - 0.5 * w) < 1e-12, 'w has weights (1/2,1/2)')
# fix phase: make the largest component real positive
w = w * np.exp(-1j * np.angle(w[np.argmax(np.abs(w))]))
uh = math.sqrt(2) * (np.outer(e, w) + np.outer(w, e)) / 2           # unit, in block hh, weight (1/2,1/2)
# (1,1) block, weight (0,0): kernel of both adjoint Cartans inside the 9-dim block
def adjM(R, M):
    return R @ M + M @ R.T


B11c = np.array([b.reshape(-1) for b in blocks['11']]).T.astype(complex)
A = np.vstack([np.array([adjM(RA, b.reshape(5, 5)).reshape(-1) for b in B11c.T]).T,
               np.array([adjM(RB, b.reshape(5, 5)).reshape(-1) for b in B11c.T]).T])
_, s, vh = np.linalg.svd(A)
check(np.sum(s < 1e-10) == 1, f'(1,1) block has one weight-(0,0) vector (singular values {np.round(s, 6)})')
c11 = vh[-1].conj()
u11 = (B11c @ c11).reshape(5, 5); u11 = u11 / np.linalg.norm(u11)
u11 = u11 * np.exp(-1j * np.angle(u11.reshape(-1)[np.argmax(np.abs(u11))]))
u00 = Z2.astype(complex)
print('   w (hh weight vector, 5-vector components) =', np.round(w, 12))
print('   u11 =\n', np.round(u11 * math.sqrt(20), 10), '\n   (times sqrt20)')

# Schur check: B_R(conj(u_c), u_c) = a_c^raw for any unit u in block c (sesquilinear, real-type irreps)
for R in (1, 14, 55):
    f = bilinear(R)
    for c, u in (('00', u00), ('hh', uh), ('11', u11)):
        val = f(u.conj(), u)
        check(abs(val - coef[R]['_raw'][c]) < 1e-12, f'R={R}: B(conj u_{c}, u_{c}) = a_{c} ({val.real:.12f})')

# ---------------- kappa: half-sector (1/2,1/2) hw over zonal, insertion R on states X ----------------
from cg_check_shared import sym_traceless_basis


def proj_traceless(T, l):
    B, _ = sym_traceless_basis(l)
    v = T.reshape(-1)
    return (B @ (B.T @ v.real) + 1j * B @ (B.T @ v.imag)).reshape((n,) * l)


def symmetrise(T):
    l = T.ndim
    return sum(np.transpose(T, p) for p in itertools.permutations(range(l))) / math.factorial(l)


def zonal_and_half(l):
    z = sym_traceless_zonal(l)
    T = w.astype(complex)
    for _ in range(l - 1):
        T = np.multiply.outer(e, T)
    h = proj_traceless(symmetrise(T.astype(complex)), l)
    h /= np.linalg.norm(h)
    return z.astype(complex), h


CONTR = {(2, 2, 2): 'ij,jk,ki->', (2, 4, 2): 'ij,ijkl,kl->', (4, 2, 4): 'ijkm,mn,ijkn->', (4, 4, 4): 'ijkl,ijmn,klmn->'}
kappa = {}
for lx, lr in ((2, 2), (4, 2), (2, 4), (4, 4)):
    zx, hx = zonal_and_half(lx)
    zr = sym_traceless_zonal(lr)
    pat = CONTR[(lx, lr, lx)]
    num = np.einsum(pat, hx.conj(), zr, hx)
    den = np.einsum(pat, zx, zr, zx)
    kap = (num / den)
    check(abs(kap.imag) < 1e-12, f'kappa real (X rank {lx}, insertion rank {lr})')
    kappa[f'X{lx}_R{lr}'] = kap.real
    print(f'   kappa(X rank {lx}, insertion rank {lr}) = {kap.real:.12f}')
check(abs(kappa['X2_R2'] - 0.5) < 1e-12 and abs(kappa['X4_R2'] - 23 / 28) < 1e-12,
      'reproduces the data-verified kappa_T = 1/2, kappa_T4 = 23/28 (Q_G insertion)')
from fractions import Fraction
for kk, v in kappa.items():
    print(f'   {kk}: {Fraction(v).limit_denominator(2000)}')

out = {'coef': {str(R): {c: coef[R][c] for c in ('00', 'hh', '11')} for R in coef},
       'coef_raw': {str(R): {c: float(coef[R]['_raw'][c]) for c in ('00', 'hh', '11')} for R in coef},
       'dims': dims, 'w_hh': [[float(x.real), float(x.imag)] for x in w],
       'u11': [[[float(x.real), float(x.imag)] for x in row] for row in u11],
       'kappa': kappa, 'pass': bool(ok)}
pathlib.Path(__file__).with_name('so4_coeffs.json').write_text(json.dumps(out, indent=1))
print('ALL_PASS' if ok else 'FAILURES')
sys.exit(0 if ok else 1)
