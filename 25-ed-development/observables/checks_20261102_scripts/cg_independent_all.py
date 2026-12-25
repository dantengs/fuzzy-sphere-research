"""Independent SO(5) CG factors for every sector, own construction.

Representations: 1, 5 direct; 14, 30, 55 = symmetric traceless tensors; 10, 35, 35p, 81 = Casimir eigenspaces of
tensor products of the above (used only where that eigenspace has exactly the irrep dimension).
SO(4) on coordinates 0..3: J_k = 1/2 eps_kij L_ij, K_k = L_0k, A = (J+K)/2, B = (J-K)/2 (own choice; |CG| does not
depend on which su(2) is called A).  Component of irrep R in sector (sA,sB): simultaneous eigenvector of
A^2, B^2, iA_3, iB_3 with sA(sA+1), sB(sB+1), m, m (m = 1/2 for 'half', 0 otherwise).  Insertion: SO(4)-singlet
component.  factor = |<z | x (x) o>|, z the sector component inside the Z isotypic subspace of X (x) O.
"""
import itertools, json, sys
import numpy as np

n = 5
def Lm(i, j):
    g = np.zeros((n, n)); g[i, j] = 1; g[j, i] = -1; return g
PAIRS = [(i, j) for i in range(n) for j in range(i + 1, n)]
GEN5 = {p: Lm(*p) for p in PAIRS}
C2 = {"1": 0, "5": 2, "10": 3, "14": 5, "35": 6, "35p": 8, "30": 9, "81": 10, "55": 14}
DIM = {"1": 1, "5": 5, "10": 10, "14": 14, "35": 35, "35p": 35, "30": 30, "81": 81, "55": 55}
SECT = {"s0_s0": (0, 0, 0.0), "half": (0.5, 0.5, 0.5), "s1_s1": (1, 1, 0.0), "s2_s2": (2, 2, 0.0)}


def sym_traceless(k):
    if k == 1: return np.eye(n)
    idx = list(itertools.product(range(n), repeat=k)); pos = {t: a for a, t in enumerate(idx)}
    S = np.zeros((n ** k, n ** k))
    perms = list(itertools.permutations(range(k)))
    for a, t in enumerate(idx):
        for p in perms: S[pos[tuple(t[q] for q in p)], a] += 1 / len(perms)
    w, v = np.linalg.eigh(S); Sym = v[:, w > 0.5]
    rest = list(itertools.product(range(n), repeat=k - 2)); rp = {t: a for a, t in enumerate(rest)}
    T = np.zeros((len(rest), n ** k))
    for t in rest:
        for i in range(n): T[rp[t], pos[(i, i) + t]] += 1
    _, s, vt = np.linalg.svd(T @ Sym)
    return Sym @ vt[(s > 1e-10).sum():].T


def tensor_gens(k, B):
    out = {}
    for p, g in GEN5.items():
        G = np.zeros((n ** k, n ** k))
        for f in range(k): G += np.kron(np.kron(np.eye(n ** f), g), np.eye(n ** (k - f - 1)))
        out[p] = B.T @ G @ B
    return out


def product_gens(ga, gb):
    da = ga[PAIRS[0]].shape[0]; db = gb[PAIRS[0]].shape[0]
    return {p: np.kron(ga[p], np.eye(db)) + np.kron(np.eye(da), gb[p]) for p in PAIRS}


def casimir(g): return -0.5 * sum(G @ G for G in g.values())


def irrep_from_product(ga, gb, c2, dim):
    gp = product_gens(ga, gb); w, v = np.linalg.eigh(casimir(gp)); V = v[:, np.abs(w - c2) < 1e-8]
    assert V.shape[1] == dim, (c2, V.shape[1], dim)
    return {p: V.T @ G @ V for p, G in gp.items()}


R = {"1": {p: np.zeros((1, 1)) for p in PAIRS}, "5": dict(GEN5)}
for name, k in (("14", 2), ("30", 3), ("55", 4)):
    R[name] = tensor_gens(k, sym_traceless(k))
R["10"] = irrep_from_product(R["5"], R["5"], 3, 10)
R["35"] = irrep_from_product(R["5"], R["14"], 6, 35)
R["35p"] = irrep_from_product(R["14"], R["14"], 8, 35)
R["81"] = irrep_from_product(R["14"], R["14"], 10, 81)
for name, g in R.items():
    assert np.allclose(casimir(g), C2[name] * np.eye(DIM[name]), atol=1e-9), name


def so4(g):
    G = lambda i, j: g[(min(i, j), max(i, j))] * (1 if i < j else -1)
    J = [G(2, 3), G(3, 1), G(1, 2)]; K = [G(0, 1), G(0, 2), G(0, 3)]
    A = [(a + b) / 2 for a, b in zip(J, K)]; Bm = [(a - b) / 2 for a, b in zip(J, K)]
    return A, Bm


def pick(g, V, sA, sB, m):
    A, B = so4(g); V = V.astype(complex)
    ops = [(-sum(a @ a for a in A), sA * (sA + 1)), (-sum(b @ b for b in B), sB * (sB + 1)), (1j * A[2], m), (1j * B[2], m)]
    for O, t in ops:
        if V.shape[1] == 0: break
        M = V.conj().T @ O @ V; w, u = np.linalg.eigh((M + M.conj().T) / 2); V = V @ u[:, np.abs(w - t) < 1e-7]
    return V


def factor(X, O, Z, sec):
    sA, sB, m = SECT[sec]
    x = pick(R[X], np.eye(DIM[X]), sA, sB, m); zown = pick(R[Z], np.eye(DIM[Z]), sA, sB, m)
    if x.shape[1] != 1 or zown.shape[1] != 1: return "sector_component_absent_or_nonunique", None
    if O == "1": return ("supported", 1.0) if X == Z else ("representation_forbidden", 0.0)
    o = pick(R[O], np.eye(DIM[O]), 0, 0, 0.0)
    if o.shape[1] != 1: return "insertion_has_no_SO4_singlet", None
    gp = product_gens(R[X], R[O]); w, v = np.linalg.eigh(casimir(gp)); E = v[:, np.abs(w - C2[Z]) < 1e-7]
    if E.shape[1] == 0: return "representation_forbidden", 0.0
    if E.shape[1] != DIM[Z]: return "irrep_multiplicity_unresolved", None
    z = pick(gp, E, sA, sB, m)
    if z.shape[1] != 1: return "coupled_component_nonunique", None
    val = float(abs(z[:, 0].conj() @ np.kron(x[:, 0], o[:, 0])))
    return ("supported" if val > 1e-10 else "component_zero"), val


table = json.load(open(sys.argv[1], encoding="utf-8"))["factors"]
worst = 0.0; nsup = 0; status_mismatch = []; by_sector = {}
for key, ref in table.items():
    X, O, Z, sec = key.split("|")
    st, val = factor(X, O, Z, sec)
    if st != ref["status"]:
        status_mismatch.append((key, ref["status"], st)); continue
    if ref["status"] in ("supported", "component_zero", "representation_forbidden"):
        d = abs((val or 0.0) - (ref["factor"] or 0.0)); worst = max(worst, d)
        by_sector.setdefault(sec, [0, 0.0]); by_sector[sec][0] += 1; by_sector[sec][1] = max(by_sector[sec][1], d)
        nsup += ref["status"] == "supported"
print(f"entries: {len(table)}; status mismatches: {len(status_mismatch)}")
for s in status_mismatch[:20]: print("  ", s)
for sec, (cnt, mx) in sorted(by_sector.items()): print(f"  sector {sec:6s}: {cnt:3d} numeric entries, max |diff| {mx:.1e}")
print(f"supported factors compared: {nsup}; max |diff| over all numeric entries: {worst:.2e}")
for k in ("5|5|10|half", "5|14|35|half", "14|14|10|half", "14|14|35p|s1_s1", "35p|5|35|s1_s1", "35p|1|35p|s1_s1",
          "35p|14|14|s1_s1", "35p|14|35p|s1_s1", "35p|14|81|s1_s1"):
    X, O, Z, sec = k.split("|"); print(f"  {k:18s} table={table[k].get('factor')}  independent={factor(X, O, Z, sec)[1]}")
