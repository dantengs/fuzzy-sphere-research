# 独立宇称核对：Fock 基上直接实现 P c†_{m,f} P⁻¹ = (−1)^{s−m} ε_f c_{−m,f̄}，检查 P²=1、[P,H]=0，
# 再用 P_phys = <v|P|v><vac|P|vac>(−1)^L 与 Tcc parity.csv 比较。不依赖 FuzzifiED。
import os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from independent_ed import build_H, apply_term
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N = int(sys.argv[1]); g = float(sys.argv[2])
Hd, Hp, st, modes, idx = build_H(N)
Hd = (Hd + Hd.T) / 2; Hp = (Hp + Hp.T) / 2
H = Hd - g * Hp
s = (N - 1) / 2
ms = [-s + i for i in range(N)]
M = len(modes)
EPS = {0: 1, 1: -1, 2: 1, 3: -1}; BAR = {0: 1, 1: 0, 2: 3, 3: 2}
full = (1 << M) - 1
pos = {x: i for i, x in enumerate(st)}
rows, cols, vals = [], [], []
for i, x in enumerate(st):
    # |x> = c†_{k1} c†_{k2} ... |0>，k1<k2<...（apply_term 约定：低位在右）。P|x> = Π η_k c_{π(k)} |full>
    occ = [k for k in range(M) if (x >> k) & 1]
    y = full; sign = 1
    # 依次从最右（作用最先）的算符算起：apply_term 里 c†_k 的符号按低位计，所以 |x> = c†_{k_n}...c†_{k_1}|0>
    for k in occ:
        m_i, f = modes[k]
        eta = (-1) ** int(round(s - ms[m_i])) * EPS[f]
        t = idx[(N - 1 - m_i, BAR[f])]
        if not (y >> t) & 1: sign = 0; break
        if bin(y & ((1 << t) - 1)).count('1') % 2: sign = -sign
        sign *= eta
        y ^= 1 << t
    if sign == 0: continue
    j = pos.get(y)
    if j is None: raise SystemExit('P leaves the sector')
    rows.append(j); cols.append(i); vals.append(float(sign))
P = sp.csr_matrix((vals, (rows, cols)), shape=(len(st), len(st)))
print('P^2-1', abs(P @ P - sp.identity(len(st))).max(), ' [P,H]', abs(P @ H - H @ P).max())
w, V = np.linalg.eigh(H.toarray())
# L² 判 L
def Lsq():
    r2, c2, v2 = [], [], []; target = {}
    for i, x in enumerate(st):
        for (mi, f), kk in idx.items():
            if mi == N - 1: continue
            a = np.sqrt(s * (s + 1) - ms[mi] * (ms[mi] + 1))
            res = apply_term(x, [(idx[(mi + 1, f)], 1), (kk, 0)])
            if res is None: continue
            yy, sg = res
            j = target.setdefault(yy, len(target))
            r2.append(j); c2.append(i); v2.append(a * sg)
    Lp = sp.csr_matrix((v2, (r2, c2)), shape=(len(target), len(st)))
    return (Lp.T @ Lp).tocsr()
L2 = Lsq(); l2 = np.einsum('ij,ij->j', V, L2 @ V)
ell = np.round((-1 + np.sqrt(1 + 4 * np.maximum(l2, 0))) / 2).astype(int)
ref = pd.read_csv(f'{A}/data/N{N:02d}/unified/spectrum_all_copies.csv')
ref['Ekey'] = ref.energy.round(7)
# 按能量簇在 P 下对角化，得到每簇的宇称（同簇同宇称才定）
vac = np.where(ell == 0)[0][0]
Pvac = float(V[:, vac] @ (P @ V[:, vac]))
print('vacuum raw', Pvac)
cl = []; i = 0
while i < len(w):
    j = i
    while j + 1 < len(w) and w[j + 1] - w[i] < 1e-7: j += 1
    cl.append((i, j)); i = j + 1
ok = bad = amb = 0; ex = []
for (i, j) in cl:
    idxs = np.arange(i, j + 1)
    L = ell[i]
    if not np.all(ell[idxs] == L): amb += 1; continue
    sub = V[:, idxs].T @ (P @ V[:, idxs])
    e = np.linalg.eigvalsh((sub + sub.T) / 2)
    Pphys = e * Pvac * (-1) ** int(L)
    r = ref[(ref.L == L) & ((ref.energy - w[i]).abs() < 1e-7)]
    if not len(r): continue
    tcc = set(r.P.dropna().astype(int).tolist())
    mine = set(np.round(Pphys).astype(int).tolist())
    if not tcc: continue
    if mine == tcc: ok += 1
    else:
        bad += 1
        if len(ex) < 8: ex.append((round(w[i], 6), int(L), sorted(mine), sorted(tcc)))
print('levels P agree', ok, 'disagree', bad, 'mixed L clusters skipped', amb, ex)
