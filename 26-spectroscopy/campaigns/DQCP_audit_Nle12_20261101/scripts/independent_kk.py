# 独立 KK 核对（不用 FuzzifiED/Tcc）：用单极谐波数值积分构造 l=1,m=0 的 n†n 与 Δ†Δ，
# 按 Tcc 文档 §7.2 的真空定标取系数，计算 L=0 源的 K² 本征值，再与 Tcc 的 projected_states 比较。
import json, os, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from math import comb, factorial, pi, sqrt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from independent_ed import build_H, apply_term
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N = int(sys.argv[1]); g = float(sys.argv[2])
Hd, Hp, st, modes, idx = build_H(N)
Hd = (Hd + Hd.T) / 2; Hp = (Hp + Hp.T) / 2
H = (Hd - g * Hp).toarray()
w, V = np.linalg.eigh(H)
s = (N - 1) / 2
ms = [-s + i for i in range(N)]
# 单极谐波 Φ_m(θ)=C_m cos^{s+m}(θ/2) sin^{s-m}(θ/2)，球面归一
def Cm(m):
    return sqrt((2 * s + 1) / (4 * pi) * comb(int(2 * s), int(s + m)))
xs, ws = np.polynomial.legendre.leggauss(4 * N + 20)  # x=cosθ
cth2 = np.sqrt((1 + xs) / 2); sth2 = np.sqrt((1 - xs) / 2)
PHI = np.array([Cm(m) * cth2 ** int(s + m) * sth2 ** int(s - m) for m in ms])
Y10 = sqrt(3 / (4 * pi)) * xs
def I4(a, b, c, d, weight):
    if abs(-ms[a] + ms[b] - ms[c] + ms[d]) > 1e-9: return 0.0
    return 2 * pi * float(np.sum(ws * PHI[a] * PHI[b] * PHI[c] * PHI[d] * weight))
pos = {x: i for i, x in enumerate(st)}
D = len(st)
def assemble(terms):
    from collections import defaultdict
    out = defaultdict(float)
    for i, s0 in enumerate(st):
        for v, ops in terms:
            r = apply_term(s0, ops)
            if r is None: continue
            s1, sg = r
            j = pos.get(s1)
            if j is not None: out[(j, i)] += v * sg
    ks = list(out)
    return sp.csr_matrix(([out[k] for k in ks], ([k[0] for k in ks], [k[1] for k in ks])), shape=(D, D))
# O1 = ∫Y10 n n ：c†_a,f c_b,f c†_c,f' c_d,f'（保持算符次序）
T1 = []; T2 = []
FL = range(4); PAIR = [(0, 1), (2, 3)]
for a in range(N):
    for b in range(N):
        for c in range(N):
            for d in range(N):
                v = I4(a, b, c, d, Y10)
                if abs(v) < 1e-13: continue
                for f in FL:
                    for f2 in FL:
                        T1.append((v, [(idx[(a, f)], 1), (idx[(b, f)], 0), (idx[(c, f2)], 1), (idx[(d, f2)], 0)]))
                # O2 = ∫Y10 Δ†Δ, Δ=Σ_seg ψ_{f1} ψ_{f2}
                for (f1, f2) in PAIR:
                    for (f3, f4) in PAIR:
                        # Δ† = ψ†_{f2} ψ†_{f1}, Δ = ψ_{f3} ψ_{f4}
                        T2.append((v, [(idx[(a, f2)], 1), (idx[(c, f1)], 1), (idx[(b, f3)], 0), (idx[(d, f4)], 0)]))
print('terms', len(T1), len(T2), flush=True)
O1 = assemble(T1); O2 = assemble(T2)
# 态识别：L² 判 L；C2 用 Tcc 标杆按能量查（只用于贴标签）
def Lsq():
    r2, c2, v2 = [], [], []; target = {}
    for i, x in enumerate(st):
        for (mi, f), kk in idx.items():
            if mi == N - 1: continue
            a = sqrt(s * (s + 1) - ms[mi] * (ms[mi] + 1))
            res = apply_term(x, [(idx[(mi + 1, f)], 1), (kk, 0)])
            if res is None: continue
            y, sg = res
            j = target.setdefault(y, len(target))
            r2.append(j); c2.append(i); v2.append(a * sg)
    Lp = sp.csr_matrix((v2, (r2, c2)), shape=(len(target), len(st)))
    return (Lp.T @ Lp).tocsr()
L2 = Lsq()
l2 = np.einsum('ij,ij->j', V, L2 @ V)
ell = np.round((-1 + np.sqrt(1 + 4 * np.maximum(l2, 0))) / 2).astype(int)
ref = pd.read_csv(f'{A}/data/N{N:02d}/unified/spectrum_all_copies.csv')
def c2_of(E, L):
    x = ref[(ref.L == L)]
    i = (x.energy - E).abs().idxmin() if len(x) else None
    return (int(x.C2i[i]), abs(float(x.energy[i] - E))) if i is not None else (None, np.inf)
L0 = np.where(ell == 0)[0]; L1 = np.where(ell == 1)[0]
E0 = w[L0[0]]
lab0 = [c2_of(w[i], 0) for i in L0]; lab1 = [c2_of(w[i], 1) for i in L1]
EJ = min(w[i] for i, (c, d) in zip(L1, lab1) if c == 3 and d < 1e-7)
alpha = 2 / (EJ - E0)
Svac = L0[0]
sing = [i for i, (c, d) in zip(L0, lab0) if c == 0 and d < 1e-7]
S = sing[1]
DS = alpha * (w[S] - E0)
ds = [i for i, (c, d) in zip(L1, lab1) if c == 0 and d < 1e-7]
dS = min(ds, key=lambda i: abs(w[i] - (w[S] + 1 / alpha)))
A1 = V[:, dS] @ (O1 @ V[:, S]); A2 = V[:, dS] @ (O2 @ V[:, S])
img = np.vstack([O1 @ V[:, Svac], O2 @ V[:, Svac]]).T
# 只保留落在 Lz=0 的 L=1 分量（O 的 l=1,m=0 分量作用真空只到 L=1）
G = img.T @ img
cal = np.array([A1, A2]); sgn = np.sign(cal[np.argmax(np.abs(cal))]); cal = cal * sgn
target = sqrt(2 * DS)
d = np.linalg.pinv(G, rcond=1e-11) @ cal
c = target * d / (cal @ d)
K = c[0] * O1 + c[1] * O2
print('alpha', alpha, 'Delta_S', DS, 'c', c, 'leak', float(c @ G @ c), 'gap_err', alpha * (w[dS] - w[S]) - 1)
M = V[:, L1].T @ (K @ V[:, L0])
print('m=0 to other L check ok', M.shape)
rows = []
cal0 = pd.read_csv(f'{A}/data/N{N:02d}/unified/calibration.csv').iloc[0]
modes_t = pd.read_csv(f'{A}/data/N{N:02d}/unified/kk_modes.csv')
for C in sorted(set(c for c, d in lab0 if c is not None)):
    si = [i for i, (c_, d) in zip(L0, lab0) if c_ == C and d < 1e-7]
    if not si: continue
    ls = [list(L0).index(i) for i in si]
    Mc = M[:, ls]
    Es = w[si]; Et = w[L1]
    mask = Et[:, None] < Es[None, :] - 1e-8
    Kc = Mc * mask
    K2 = 3 * Kc.T @ Kc
    e = np.linalg.eigvalsh(K2)
    rows.append(dict(C2=C, n=len(si), k2_small=[round(float(x), 6) for x in np.unique(np.round(e, 8))[:6]]))
    print(C, len(si), np.unique(np.round(e, 6))[:8])
# Tcc 同通道的 K²：取 (0,0) L=0（X=±）或相应块的全部投影模式
t = modes_t[(modes_t.L == 0) & (modes_t.threshold == modes_t.threshold.max())]
print(t.groupby(['pair', 'C2']).K2.apply(lambda x: np.round(np.sort(x.values)[:6], 6).tolist()).to_string())
print('Tcc coefficients', cal0.c1, cal0.c2, 'ratio', cal0.c2 / cal0.c1, 'mine ratio', c[1] / c[0])
json.dump(rows, open(f'{A}/compare/indep_kk_N{N}.json', 'w'))
