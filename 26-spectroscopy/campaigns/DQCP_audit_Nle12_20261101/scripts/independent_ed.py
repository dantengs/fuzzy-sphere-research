# 独立 ED：不用 FuzzifiED/Tcc，只按物理定义从头写四味半满 LLL 模型，核对 Tcc 标杆的 H 与 C2。
# H(g) = H_den - g H_pair，H_den = 2 Σ_l... 只取 V0：
#   n_{m}(θ) 密度算符的接触相互作用 = Σ U_{m1 m2 m3 m4} c†_{m1 f} c†_{m2 f'} c_{m3 f'} c_{m4 f}
#   H_pair = Σ U_{m1 m2 m3 m4} Δ†_{m1 m2} Δ_{m3 m4}，Δ = Σ_segments c_{m,f1} c_{m',f2} 形式
# 为避开约定差异，配对项按 Tcc 文档 §1.2 的定义逐项写，再与 Tcc 的能量比。
# 这是"定义层"检查：若 H 写法差一个系数，能量就对不上。
import itertools, sys, json, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from sympy.physics.wigner import wigner_3j
from functools import lru_cache

def build(N, flavors=4):
    s = (N - 1) / 2
    ms = [-s + i for i in range(N)]
    # V0 通道矩阵元：U_{m1 m2 m3 m4} = V0 (2N-1) (s s N-1; m1 m2 -m1-m2)(s s N-1; m4 m3 -m3-m4)
    U = {}
    for i1, m1 in enumerate(ms):
        for i2, m2 in enumerate(ms):
            for i3, m3 in enumerate(ms):
                m4 = m1 + m2 - m3
                if abs(m4) > s + 1e-9: continue
                i4 = int(round(m4 + s))
                a = float(wigner_3j(s, s, N - 1, m1, m2, -m1 - m2))
                b = float(wigner_3j(s, s, N - 1, m4, m3, -m3 - m4))
                v = (2 * (N - 1) + 1) * a * b
                if abs(v) > 1e-14: U[(i1, i2, i3, i4)] = v
    return ms, U

def basis(N, nf=4, Ne=None, Lz2=0):
    Ne = Ne if Ne is not None else 2 * N
    s = (N - 1) / 2
    ms = [-s + i for i in range(N)]
    modes = [(i, f) for i in range(N) for f in range(nf)]
    idx = {m: k for k, m in enumerate(modes)}
    # 守恒量：总粒子数、Lz=0、每味 Sz 分段（n1-n2=0, n3-n4=0, n1+n2=Ne_A 不限）
    states = []
    M = len(modes)
    mval = [ms[i] for i, f in modes]
    fval = [f for i, f in modes]
    def rec(start, left, lz, dz12, dz34, cur):
        if left == 0:
            if abs(lz) < 1e-9 and dz12 == 0 and dz34 == 0: states.append(cur)
            return
        for k in range(start, M - left + 1):
            f = fval[k]
            rec(k + 1, left - 1, lz + mval[k], dz12 + (1 if f == 0 else -1 if f == 1 else 0), dz34 + (1 if f == 2 else -1 if f == 3 else 0), cur | (1 << k))
    rec(0, Ne, 0.0, 0, 0, 0)
    return modes, idx, sorted(states)

def apply_term(st, ops):
    """ops: [(k, dag)] 从右到左作用。返回 (新态, 符号) 或 None。"""
    sign = 1
    for k, dag in reversed(ops):
        occ = (st >> k) & 1
        if dag == occ: return None
        if bin(st & ((1 << k) - 1)).count('1') % 2: sign = -sign
        st ^= (1 << k)
    return st, sign

def build_H(N):
    ms, U = build(N)
    modes, idx, st = basis(N)
    pos = {s: i for i, s in enumerate(st)}
    D = len(st)
    print('dim', D, 'U terms', len(U), flush=True)
    rows_d, cols_d, vals_d = [], [], []
    rows_p, cols_p, vals_p = [], [], []
    FL = range(4)
    # H_den：四味总密度的 V0 接触相互作用：Σ_{f,f'} U c†_{1f} c†_{2f'} c_{3f'} c_{4f}
    terms_d = []
    for (a, b, c, d), v in U.items():
        for f in FL:
            for f2 in FL:
                terms_d.append((v, [(idx[(a, f)], 1), (idx[(b, f2)], 1), (idx[(c, f2)], 0), (idx[(d, f)], 0)]))
    # H_pair：(Δ_A+Δ_B)†(Δ_A+Δ_B) 的 V0 通道，Δ_seg = c_{f1} c_{f2}，A=(0,1), B=(2,3)
    # 对应 Σ U c†_{1,f1} c†_{2,f2} c_{3,f2'} c_{4,f1'}，(f1,f2),(f1',f2') ∈ {(0,1),(2,3)}
    terms_p = []
    PAIR = [(0, 1), (2, 3)]
    for (a, b, c, d), v in U.items():
        for (f1, f2) in PAIR:
            for (f3, f4) in PAIR:
                terms_p.append((v, [(idx[(a, f1)], 1), (idx[(b, f2)], 1), (idx[(c, f4)], 0), (idx[(d, f3)], 0)]))
    print('terms', len(terms_d), len(terms_p), flush=True)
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
    t = time.time()
    Hd = assemble(terms_d); print('Hd', Hd.nnz, time.time() - t, flush=True)
    Hp = assemble(terms_p); print('Hp', Hp.nnz, time.time() - t, flush=True)
    return Hd, Hp, st, modes, idx

if __name__ == '__main__':
    N = int(sys.argv[1]); g = float(sys.argv[2]); k = int(sys.argv[3]) if len(sys.argv) > 3 else 30
    Hd, Hp, st, modes, idx = build_H(N)
    Hd = (Hd + Hd.T) / 2; Hp = (Hp + Hp.T) / 2
    H = Hd - g * Hp
    print('H asym', abs(H - H.T).max())
    if H.shape[0] < 3000:
        w = np.linalg.eigvalsh(H.toarray())
    else:
        w = np.sort(sla.eigsh(H, k=k, which='SA', tol=1e-11, return_eigenvectors=False))
    json.dump(dict(N=N, g=g, dim=H.shape[0], E=w[:k].tolist()), open(sys.argv[4], 'w'))
    print(w[:12])
