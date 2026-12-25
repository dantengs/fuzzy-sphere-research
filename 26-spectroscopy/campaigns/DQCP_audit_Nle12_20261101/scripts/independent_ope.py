# 独立 OPE 核对（不用 FuzzifiED/Tcc）：用 independent_ed 的 H 求本征态，
# 直接算 φφS、φφT14 的比值，并给出与 Tcc ope3_named 的差。
# n0 = (1/N)^(?) Σ_m Σ_f s_f c†_{m f} c_{m f}，s=(+,+,-,-)，比值与整体归一无关。
# f_φφS = |<φ|n0|S>|/|<φ|n0|0>|；f_φφT14 = (√5/2) * sqrt(Σ_T |<φ|n0|T_i>|²)/|<φ|n0|0>|（T 的零权重简并子空间内求和）。
import sys, json, os
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from independent_ed import build_H
N = int(sys.argv[1]); g = float(sys.argv[2]); k = int(sys.argv[3]); out = sys.argv[4]
Hd, Hp, st, modes, idx = build_H(N)
Hd = (Hd + Hd.T) / 2; Hp = (Hp + Hp.T) / 2
H = Hd - g * Hp
sgn = np.array([+1, +1, -1, -1])
diag = np.zeros(len(st))
for i, s in enumerate(st):
    t = 0
    for (m, f), kk in idx.items():
        if (s >> kk) & 1: t += sgn[f]
    diag[i] = t
n0 = sp.diags(diag)
# Lz=0 内 L=0 判别：用 L^2
def Lsq():
    s = (N - 1) / 2
    ms = [-s + i for i in range(N)]
    rows, cols, vals = [], [], []
    pos = {x: i for i, x in enumerate(st)}
    from independent_ed import apply_term
    # L+ = Σ sqrt(s(s+1)-m(m+1)) c†_{m+1} c_m；L^2 = L- L+ + Lz(Lz+1)，Lz=0 上 L^2 = L- L+ = (L+)† L+
    # 只作用在 Lz=0 基，L+ 映到 Lz=1；用字典记录
    target = {}
    r2, c2, v2 = [], [], []
    for i, x in enumerate(st):
        for (mi, f), kk in idx.items():
            if mi == N - 1: continue
            a = np.sqrt(s * (s + 1) - ms[mi] * (ms[mi] + 1))
            res = apply_term(x, [(idx[(mi + 1, f)], 1), (kk, 0)])
            if res is None: continue
            y, sg = res
            j = target.setdefault(y, len(target))
            r2.append(j); c2.append(i); v2.append(a * sg)
    Lp = sp.csr_matrix((v2, (r2, c2)), shape=(len(target), len(st)))
    return (Lp.T @ Lp).tocsr()
L2 = Lsq()
if H.shape[0] <= 6000:
    w, V = np.linalg.eigh(H.toarray())
else:
    w, V = sla.eigsh(H.tocsc(), k=k, which='SA', tol=1e-11)
    o = np.argsort(w); w = w[o]; V = V[:, o]
l2 = np.einsum('ij,ij->j', V, L2 @ V)
rows = [(float(w[i]), float(l2[i])) for i in range(min(k, len(w)))]
L0 = [i for i in range(len(w)) if abs(l2[i]) < 1e-6]
# 按能量分簇
vac = L0[0]
# φ：对 vac 作用 n0 有最大重叠的第一个 L=0 态
amp = np.abs(V[:, L0].T @ (n0 @ V[:, vac]))
phi_i = L0[int(np.argmax(amp))]
Ephi = w[phi_i]; norm = abs(V[:, vac] @ (n0 @ V[:, phi_i]))
A = n0 @ V[:, phi_i]
res = []
i = 0
L0E = w[L0]
clusters = []
for ii in L0:
    if clusters and abs(w[ii] - w[clusters[-1][0]]) < 1e-7: clusters[-1].append(ii)
    else: clusters.append([ii])
for c in clusters:
    v = np.sqrt(np.sum((V[:, c].T @ A) ** 2)) / norm
    res.append(dict(E=float(w[c[0]]), mult=len(c), amp_over_norm=float(v)))
out_d = dict(N=N, g=g, dim=H.shape[0], E_vac=float(w[vac]), E_phi=float(Ephi), norm_n0=float(norm), clusters=res)
json.dump(out_d, open(out, 'w'), indent=0)
for r in res[:14]: print(r)
print('E0', w[vac], 'Ephi', Ephi, 'norm', norm)
