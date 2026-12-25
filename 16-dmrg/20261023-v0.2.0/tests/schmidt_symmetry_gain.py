"""Mid-cut Schmidt spectra of ED eigenstates: kept multiplets vs truncation for
U(1) only, diagonal SU(2) (v0.1.0) and SU(2)_A x SU(2)_B.

    python tests/schmidt_symmetry_gain.py N g
Cut between orbital m = N/2-1 and N/2 (DMRG bond in the middle of the 2N-site chain).
"""
import os, sys
from collections import defaultdict
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from fsdmrg import model as M, ed  # noqa: E402


def states_of(nm, g, nev=40):
    st = ed.sector_states(nm, (2 * nm, 0, 0, 0))
    mats = {k: ed.matrix(o, st) for k, o in
            {"H": M.hamiltonian(nm, g), "L2": M.l_squared(nm), "C2": M.casimir_sp4(nm),
             "SA2": M.su2_segment_square(nm, (0, 2))}.items()}
    e, v = ed.lowest(mats["H"], nev)
    X = mats["C2"] + 0.37 * mats["L2"] + 0.11 * mats["SA2"]
    out, i = [], 0
    while i < len(e):
        j = i
        while j + 1 < len(e) and abs(e[j + 1] - e[i]) < 1e-8:
            j += 1
        blk = v[:, i:j + 1]
        w, u = np.linalg.eigh(blk.T @ (X @ blk))
        for k in range(u.shape[1]):
            x = blk @ u[:, k]
            out.append(dict(E=e[i], x=x, C2=x @ mats["C2"] @ x, L2=x @ mats["L2"] @ x, SA2=x @ mats["SA2"] @ x))
        i = j + 1
    return st, out


def schmidt_blocks(nm, st, x, mcut):
    nl = 4 * mcut
    maskL = (1 << nl) - 1
    left, right = st & maskL, st >> nl
    ch = M.charges(nm)       # [Ne?, Lz2, Q13, Q24] per orbital
    def qn(bits, off):
        q = np.zeros((bits.size, 4), np.int64)
        for o in range(nl if off == 0 else 4 * nm - nl):
            occ = (bits >> o) & 1
            oo = o + off
            q[:, 0] += occ
            q[:, 1] += occ * ch[1][oo]; q[:, 2] += occ * ch[2][oo]; q[:, 3] += occ * ch[3][oo]
        return q
    qL = qn(left, 0)
    blocks = defaultdict(list)
    for i in range(st.size):
        blocks[tuple(qL[i])].append(i)
    spec = {}
    for key, idx in blocks.items():
        idx = np.array(idx)
        l_u, li = np.unique(left[idx], return_inverse=True)
        r_u, ri = np.unique(right[idx], return_inverse=True)
        Mtx = np.zeros((l_u.size, r_u.size))
        Mtx[li, ri] = x[idx]
        s = np.linalg.svd(Mtx, compute_uv=False)
        spec[key] = s ** 2
    return spec


def hw_diff(spec_fn, base, steps, tol=1e-9):
    """multiset inclusion-exclusion of eigenvalue lists -> highest-weight eigenvalues."""
    from itertools import product
    pos, neg = [], []
    for eps in product((0, 1), repeat=len(steps)):
        key = tuple(b + sum(e * s[i] for e, s in zip(eps, steps)) for i, b in enumerate(base))
        lst = list(spec_fn(key))
        (pos if sum(eps) % 2 == 0 else neg).extend(lst)
    pos = sorted(pos, reverse=True); neg = sorted(neg, reverse=True)
    out = []
    j = 0
    used = [False] * len(neg)
    for p in pos:
        hit = False
        for k in range(len(neg)):
            if not used[k] and abs(neg[k] - p) <= tol * max(p, 1e-30) + 1e-15:
                used[k] = True; hit = True; break
        if not hit:
            out.append(p)
    return out


def multiplets(spec):
    """returns lists of (weight per state, dim) for U1, diag SU2, SU2xSU2."""
    u1 = [(w, 1) for v in spec.values() for w in v if w > 1e-14]
    keys = set(spec)
    get = lambda k: [w for w in spec.get(k, []) if w > 1e-14]
    ab = []
    for (n, lz, q1, q2) in keys:
        if q1 < 0 or q2 < 0:
            continue
        for w in hw_diff(get, (n, lz, q1, q2), [(0, 0, 2, 0), (0, 0, 0, 2)]):
            ab.append((w, (q1 + 1) * (q2 + 1)))
    # diag SU2: group by total Q = q1+q2
    tot = defaultdict(list)
    for (n, lz, q1, q2), v in spec.items():
        tot[(n, lz, q1 + q2)].extend(w for w in v if w > 1e-14)
    dg = []
    for (n, lz, Q) in tot:
        if Q < 0:
            continue
        for w in hw_diff(lambda k: tot.get(k, []), (n, lz, Q), [(0, 0, 2)]):
            dg.append((w, Q + 1))
    return u1, dg, ab


def kept(mult, eps):
    m = sorted(mult, key=lambda t: -t[0])
    tot = sum(w * d for w, d in m)
    acc = 0.0
    for i, (w, d) in enumerate(m):
        acc += w * d
        if tot - acc <= eps:
            return i + 1
    return len(m)


def main():
    nm = int(sys.argv[1]); g = float(sys.argv[2])
    st, lab = states_of(nm, g)
    def pick(c2, ordinal=1, l2=0.0):
        h = [s for s in lab if abs(s["C2"] - c2) < 1e-6 and abs(s["L2"] - l2) < 1e-6 and abs(s["SA2"]) < 1e-6]
        return h[ordinal - 1]
    targets = {"vacuum": pick(0), "S": pick(0, 2), "phi00": pick(2), "T00": pick(5)}
    for mcut in sorted({nm // 2, (nm + 1) // 2}):
        print(f"N={nm} cut after m={mcut - 1}")
        for name, s in targets.items():
            spec = schmidt_blocks(nm, st, s["x"], mcut)
            u1, dg, ab = multiplets(spec)
            row = []
            for eps in (1e-5, 1e-6, 1e-7, 1e-8):
                a, b, c = kept(u1, eps), kept(dg, eps), kept(ab, eps)
                row.append(f"eps={eps:.0e}: U1 {a:5d} SU2 {b:5d} SU2xSU2 {c:5d} ({b / c:.2f}x)")
            print(f"  {name:7s} weights {sum(w*d for w,d in ab):.6f} | " + " | ".join(row))


if __name__ == "__main__":
    main()
