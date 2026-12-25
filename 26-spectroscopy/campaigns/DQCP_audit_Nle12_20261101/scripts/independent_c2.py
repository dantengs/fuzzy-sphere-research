# 独立 SO(5) Casimir 核对：用 sp(4) 的 10 个生成元 T_a = Σ_m ψ†_m t_a ψ_m 直接算 C2 = Σ_a ||T_a ψ||²，
# 归一化 tr(t_a t_b)=δ_ab/2（给出 C2(5)=2, C2(10)=3, C2(14)=5）。奇偶 N 都查，专门针对偶 N 相位问题。
import os, sys, collections
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.sparse.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from independent_ed import build_H, apply_term
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N = int(sys.argv[1]); g = float(sys.argv[2]); kcut = int(sys.argv[3]) if len(sys.argv) > 3 else 0
Hd, Hp, st, modes, idx = build_H(N)
Hd = (Hd + Hd.T) / 2; Hp = (Hp + Hp.T) / 2
H = Hd - g * Hp
# 生成元：Hermitian t 满足 t^T Ω + Ω t = 0，Ω=iσ_y⊕iσ_y（Δ=c1c2+c3c4 不变）
Om = np.zeros((4, 4)); Om[0, 1] = 1; Om[1, 0] = -1; Om[2, 3] = 1; Om[3, 2] = -1
basis = []
for i in range(4):
    for j in range(4):
        for ph in (1, 1j):
            X = np.zeros((4, 4), complex); X[i, j] = ph; X = X + X.conj().T
            if np.linalg.norm(X) > 0: basis.append(X)
vec = np.array([np.concatenate([(X.T @ Om + Om @ X).real.ravel(), (X.T @ Om + Om @ X).imag.ravel()]) for X in basis]).T
u, sv, vt = np.linalg.svd(vec)
null = vt[np.sum(sv > 1e-10):]
gens = []
for c in null:
    T = sum(ci * X for ci, X in zip(c, basis))
    for G in gens: T = T - np.trace(G @ T) / np.trace(G @ G) * G
    if np.linalg.norm(T) > 1e-8:
        gens.append(T / np.sqrt(2 * np.trace(T @ T).real))
print('n generators', len(gens))
assert len(gens) == 10
# E_ij = Σ_m c†_{m,i} c_{m,j} 映到并集目标基
target = {}
E = {}
for i in range(4):
    for j in range(4):
        r, c, v = [], [], []
        for k, x in enumerate(st):
            for m in range(N):
                res = apply_term(x, [(idx[(m, i)], 1), (idx[(m, j)], 0)])
                if res is None: continue
                y, sg = res
                t = target.setdefault(y, len(target))
                r.append(t); c.append(k); v.append(float(sg))
        E[(i, j)] = (r, c, v)
n_t = len(target)
Emat = {k: sp.csr_matrix((v[2], (v[0], v[1])), shape=(n_t, len(st))) for k, v in E.items()}
Ta = [sum(G[i, j] * Emat[(i, j)] for i in range(4) for j in range(4) if abs(G[i, j]) > 1e-14) for G in gens]
if kcut and H.shape[0] > 6000:
    w, V = sla.eigsh(H.tocsc(), k=kcut, which='SA', tol=1e-10); o = np.argsort(w); w = w[o]; V = V[:, o]
else:
    w, V = np.linalg.eigh(H.toarray())
C = np.zeros(V.shape[1])
for T in Ta:
    im = T @ V
    C += np.sum(np.abs(im) ** 2, axis=0)
print('C2 first', np.round(C[:12], 6), 'E first', np.round(w[:6], 6))
ref = pd.read_csv(f'{A}/data/N{N:02d}/unified/levels_dedup.csv')
ok = bad = 0; ex = []; miss = 0
for r in ref[ref.Delta <= 6.0].itertuples():
    d = np.abs(w - r.energy)
    i = np.where(d < 1e-7)[0]
    if not len(i):
        miss += 1; continue
    # 簇内可能含不同 C2 的偶然简并，取 C 的集合
    cs = set(np.round(C[i], 5).tolist())
    if any(abs(x - r.C2) < 1e-4 for x in cs): ok += 1
    else:
        bad += 1; ex.append((round(r.energy, 6), r.L, r.C2, sorted(cs)))
print('levels Delta<=6: C2 agree', ok, 'disagree', bad, 'not_found_in_zero_weight_window', miss, ex[:6])
