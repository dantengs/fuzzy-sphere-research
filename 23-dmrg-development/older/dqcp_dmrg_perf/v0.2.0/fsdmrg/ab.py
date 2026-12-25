"""SU(2)_A x SU(2)_B adapted operators and block2 driver (v0.2 prototype).

Sites = spatial orbitals p = 2m + seg (seg 0 = A = flavours (1,3), seg 1 = B = flavours (2,4)),
spin up = flavours {1,2}, down = {3,4}.  SU(2)_A acts only on A sites and SU(2)_B only on B
sites, so both are on-site symmetries and can be used as two independent non-Abelian quantum
numbers (block2 SAny groups U1Fermi, SU2, SU2, SU2, SU2, U1[Lz]).

Any two-body operator that conserves N and is a scalar of SU(2)_A x SU(2)_B is a sum of
  intra  : all four operators in one segment (spin-free integrals of that segment),
  dens   : E^A_ab E^B_cd = sum_{s,t} c+_{a s} c+_{c t} c_{d t} c_{b s}      (a,b in A; c,d in B)
  pair   : Delta+_ab Delta_cd,  Delta+_ab = c+_{a up} c+_{b dn} - c+_{a dn} c+_{b up}
           (a,b in one segment, c,d in the other; Delta_cd = (Delta+_cd)^+)
and one-body terms inside one segment.  A part with an odd number of operators in a segment, a
spin-flip part, or inter-segment hopping would break the symmetry; `decompose` reconstructs
the full four-flavour operator and raises unless the round trip is exact (the gate).
"""
from __future__ import annotations

import numpy as np

from .model import Op
from .spinfree import split, spin_orbital, extract as sf_extract, reconstruct as sf_reconstruct, op_difference

LZ_SLOT = 5        # SX values: [N, twosA_low, twosA, twosB_low, twosB, Lz]


def seg_of(p):
    return p % 2


def decompose(op: Op, nm: int, name: str = "op", tol: float = 1e-12):
    K = 2 * nm
    intra = Op(const=op.const)
    W = np.zeros((K, K, K, K))
    Q = np.zeros((K, K, K, K))          # coefficient of c+_{a up} c+_{b dn} c_{d dn} c_{c up}
    for (a, b), v in op.one.items():
        if seg_of(split(a)[0]) != seg_of(split(b)[0]):
            raise ValueError(f"{name}: inter-segment hopping {a},{b} = {v}")
        intra.add_one(a, b, v)
    for (x, y, z, w), v in op.two.items():
        so = [split(o) for o in (x, y, z, w)]
        sg = [seg_of(p) for p, _ in so]
        if sg[0] == sg[1] == sg[2] == sg[3]:
            intra.add_two(x, y, z, w, v)
        elif sg[0] != sg[1] and sg[2] != sg[3]:
            s = 1.0
            (pa, sa), (pc, sc) = (so[0], so[1]) if sg[0] == 0 else (so[1], so[0])
            if sg[0] != 0:
                s = -s
            (pd, sd), (pb, sb) = (so[2], so[3]) if sg[2] == 1 else (so[3], so[2])
            if sg[2] != 1:
                s = -s
            if sa == 0 and sb == 0 and sc == 0 and sd == 0:
                W[pa, pb, pc, pd] += s * v
        elif sg[0] == sg[1] and sg[2] == sg[3]:
            # c+_x c+_y c_z c_w ; want component c+_{a up} c+_{b dn} c_{d dn} c_{c up}
            s = 1.0
            (p1, s1), (p2, s2) = so[0], so[1]
            if s1 == s2:
                continue
            if s1 == 0:
                pa, pb = p1, p2
            else:
                pa, pb, s = p2, p1, -s
            (p3, s3), (p4, s4) = so[2], so[3]
            if s3 == s4:
                continue
            if s3 == 1:           # c_{d dn} c_{c up}
                pd, pc = p3, p4
            else:
                pd, pc, s = p4, p3, -s
            Q[pa, pb, pc, pd] += s * v
        else:
            raise ValueError(f"{name}: term {(x, y, z, w)} breaks SU(2)_A x SU(2)_B (segments {sg})")
    e0, h, g = sf_extract(intra, nm)
    g = 0.5 * (g + g.transpose(2, 3, 0, 1))
    Kp = Q / 4.0                         # Delta+_ab Delta_cd coefficient (symmetrised below)
    Kp = 0.25 * (Kp + Kp.transpose(1, 0, 2, 3) + Kp.transpose(0, 1, 3, 2) + Kp.transpose(1, 0, 3, 2))
    parts = dict(e0=e0, h=h, g=g, W=W, P=Kp)
    rec = reconstruct(parts, nm)
    err = op_difference(rec, op.pruned(1e-15))
    rep = dict(name=name, roundtrip_error=err, n_h=int(np.count_nonzero(np.abs(h) > 1e-15)),
               n_g=int(np.count_nonzero(np.abs(g) > 1e-15)), n_W=int(np.count_nonzero(np.abs(W) > 1e-15)),
               n_P=int(np.count_nonzero(np.abs(Kp) > 1e-15)))
    if err > tol:
        raise ValueError(f"SU(2)xSU(2) gate failed: {rep}")
    return parts, rep


def _delta_dag(op_terms, a, b):
    """Delta+_ab as list of (coef, (o1, o2)) for c+_{o1} c+_{o2}."""
    return [(1.0, (spin_orbital(a, 0), spin_orbital(b, 1))), (-1.0, (spin_orbital(a, 1), spin_orbital(b, 0)))]


def reconstruct(parts, nm) -> Op:
    op = sf_reconstruct(parts["e0"], parts["h"], parts["g"], nm)
    W, P = parts["W"], parts["P"]
    for a, b, c, d in zip(*np.nonzero(np.abs(W) > 1e-15)):
        v = W[a, b, c, d]
        for s in (0, 1):
            for t in (0, 1):
                op.add_two(spin_orbital(a, s), spin_orbital(c, t), spin_orbital(d, t), spin_orbital(b, s), v)
    for a, b, c, d in zip(*np.nonzero(np.abs(P) > 1e-15)):
        v = P[a, b, c, d]
        for ca, (o1, o2) in _delta_dag(None, a, b):
            for cc, (o3, o4) in _delta_dag(None, c, d):
                # Delta_cd = (c+_o3 c+_o4)^+ = c_o4 c_o3
                op.add_two(o1, o2, o4, o3, v * ca * cc)
    return op.pruned(1e-15)


# ----------------------------------------------------------------------------- block2
def make_driver(nm: int, twos_a: int, twos_b: int, two_lz: int, *, scratch: str, n_threads: int,
                stack_mem: int = 1 << 30, mpi=None, n_mkl_threads: int = 1):
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes

    if n_mkl_threads < 1 or n_threads < 1 or n_threads % n_mkl_threads:
        raise ValueError("MKL threads must divide the per-rank thread budget")
    d = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SAnySU2, n_threads=n_threads,
                   stack_mem=stack_mem, mpi=mpi, n_mkl_threads=n_mkl_threads)
    d.set_symmetry_groups("U1Fermi", "SU2", "SU2", "SU2", "SU2", "U1")
    Q = d.bw.SX
    K = 2 * nm
    lz = [2 * (p // 2) - (nm - 1) for p in range(K)]
    site_basis = []
    for p in range(K):
        one = Q(1, 1, 1, 0, 0, lz[p]) if seg_of(p) == 0 else Q(1, 0, 0, 1, 1, lz[p])
        site_basis.append([(Q(0, 0, 0, 0, 0, 0), 1), (one, 1), (Q(2, 0, 0, 0, 0, 2 * lz[p]), 1)])
    Cm = np.array([[0, 0, 0], [1, 0, 0], [0, -(2 ** 0.5), 0]])
    Dm = np.array([[0, 2 ** 0.5, 0], [0, 0, 1], [0, 0, 0]])
    # distinct letters per segment: block2 takes the quantum of an orbital-independent leaf from
    # the first site that has that operator, so A (C, D) and B (c, d) must not share names.
    opsA = {"": np.eye(3), "C": Cm, "D": Dm}
    opsB = {"": np.eye(3), "c": Cm, "d": Dm}
    d.initialize_system(n_sites=K, vacuum=Q(0, 0, 0, 0, 0, 0),
                        target=Q(2 * nm, twos_a, twos_a, twos_b, twos_b, two_lz),
                        hamil_init=False, orb_sym=[1] * K)
    gh = d.get_custom_hamiltonian(site_basis, [opsA if seg_of(p) == 0 else opsB for p in range(K)],
                                  orb_dependent_ops="")
    cls = gh.__class__
    orig_su2 = cls.get_su2_string_quantum

    def get_string_quanta(self, ref, expr, idxs, k):
        l, r = ref[k], ref[-1] - ref[k]
        letters = [x for x in expr if x in "CDcd"]
        for j, (ex, ix) in enumerate(zip(letters, idxs)):
            dz = lz[ix] if ex in "Cc" else -lz[ix]
            if j < k:
                l.values[LZ_SLOT] += dz
            else:
                r.values[LZ_SLOT] += dz
        return l, r

    def get_su2_string_quantum(self, expr, idxs):
        q = orig_su2(self, expr, idxs)
        if len(expr) == 1 and len(idxs) == 0:
            q.values[LZ_SLOT] = 0
        return q

    cls.get_string_quanta = get_string_quanta
    cls.get_su2_string_quantum = get_su2_string_quantum
    d.ghamil = gh
    d._fs_lz = lz
    return d



# ----------------------------------------------------------------------------- generic MPO
# Every normal-ordered four-flavour term is reordered (stable sort by site; same-site operators
# never swapped) and written as a RIGHT-nested coupling tree over site groups, the canonical form
# block2's SU(2) string-quanta code expects ("(.+(.+(.+.)j)j')J").  Each internal node carries a
# label [2jA,2jB]; because SU(2)_A and SU(2)_B factorise, the node coefficient is CG_A * CG_B.
# For each (letters, segments, site-group structure) shape the invariant tree tensors are built
# once; the spin-component tensor of every term is then projected onto them (least squares) and
# the residual is the symmetry gate.
from functools import lru_cache
import itertools

from .model import wigner3j_2


@lru_cache(maxsize=None)
def cg2(j1, m1, j2, m2, j, m):
    """<j1 m1 j2 m2 | j m>, all arguments doubled."""
    if m1 + m2 != m:
        return 0.0
    w = wigner3j_2(j1, j2, j, m1, m2, -m)
    if w == 0.0:
        return 0.0
    ph = -1 if ((j1 - j2 + m) // 2) % 2 else 1
    return ph * np.sqrt(j + 1.0) * w


def _tree(groups):
    """groups: list of tuples of op positions.  Returns nested structure: leaf = int (op pos),
    node = (left, right).  Within a site group and across groups: right-nested."""
    def rn(items):
        return items[0] if len(items) == 1 else (items[0], rn(items[1:]))
    sub = [rn(list(gp)) for gp in groups]
    return rn(sub)


def _nodes(t):
    out = []
    def walk(x):
        if isinstance(x, tuple):
            walk(x[0]); walk(x[1]); out.append(x)
    walk(t)
    return out       # post-order, root last


def _spin_options(t, segs, lab):
    """possible [jA, jB] (doubled) of subtree t given labels lab (dict node->label) partially."""
    if not isinstance(t, tuple):
        return [(1, 0)] if segs[t] == 0 else [(0, 1)]
    L = _spin_options(t[0], segs, lab) if t[0] not in lab else [lab[t[0]]]
    R = _spin_options(t[1], segs, lab) if t[1] not in lab else [lab[t[1]]]
    res = set()
    for (a1, b1), (a2, b2) in itertools.product(L, R):
        for a in range(abs(a1 - a2), a1 + a2 + 1, 2):
            for b in range(abs(b1 - b2), b1 + b2 + 1, 2):
                res.add((a, b))
    return sorted(res)


def _assignments(t, segs):
    nodes = _nodes(t)
    out = []

    def rec(i, lab):
        if i == len(nodes):
            if lab[nodes[-1]] == (0, 0):
                out.append(dict(lab))
            return
        nd = nodes[i]
        for q in _spin_options(nd, segs, lab):
            lab[nd] = q
            rec(i + 1, lab)
            del lab[nd]
    rec(0, {})
    return out


def _tensor(t, segs, lab, n):
    """full tensor over the n op m-values (index bit=0 -> m=+1/2, 1 -> -1/2)."""
    def rec(x):
        # returns dict: (mA, mB, ops-config tuple) -> amp; config entries m (doubled) or None
        if not isinstance(x, tuple):
            cfg = {}
            for m in (1, -1):
                key = [None] * n
                key[x] = m
                if segs[x] == 0:
                    cfg[(1, m, 0, 0, tuple(key))] = 1.0
                else:
                    cfg[(0, 0, 1, m, tuple(key))] = 1.0
            return cfg
        L, R = rec(x[0]), rec(x[1])
        jA, jB = lab[x]
        res = {}
        for (ja1, ma1, jb1, mb1, k1), v1 in L.items():
            for (ja2, ma2, jb2, mb2, k2), v2 in R.items():
                ma, mb = ma1 + ma2, mb1 + mb2
                if abs(ma) > jA or abs(mb) > jB:
                    continue
                c = cg2(ja1, ma1, ja2, ma2, jA, ma) * cg2(jb1, mb1, jb2, mb2, jB, mb)
                if c == 0.0:
                    continue
                key = tuple(a if a is not None else b for a, b in zip(k1, k2))
                kk = (jA, ma, jB, mb, key)
                res[kk] = res.get(kk, 0.0) + v1 * v2 * c
        return res
    vec = np.zeros(2 ** n)
    for (jA, ma, jB, mb, key), v in rec(t).items():
        if ma == 0 and mb == 0:
            idx = sum((0 if m == 1 else 1) << (n - 1 - i) for i, m in enumerate(key))
            vec[idx] += v
    return vec


def _expr(t, letters, lab, segs):
    if not isinstance(t, tuple):
        return letters[t] if segs[t] == 0 else letters[t].lower()
    a, b = lab[t]
    return f"({_expr(t[0], letters, lab, segs)}+{_expr(t[1], letters, lab, segs)})[{a},{b}]"


@lru_cache(maxsize=None)
def _canon_map(letters, groups):
    """Same-site identical letters anticommute (C_m C_m' = -C_m' C_m, C_m C_m = 0): map every
    m-configuration to a canonical one -> (index, sign) or None."""
    n = len(letters)
    runs = [(g[i], g[i + 1]) for g in groups for i in range(len(g) - 1) if letters[g[i]] == letters[g[i + 1]]]
    out = []
    for idx in range(2 ** n):
        bits = [(idx >> (n - 1 - i)) & 1 for i in range(n)]
        sign, ok = 1, True
        for i, j in runs:
            if bits[i] == bits[j]:
                ok = False; break
            if bits[i] == 1:
                bits[i], bits[j], sign = 0, 1, -sign
        out.append((sum(b << (n - 1 - i) for i, b in enumerate(bits)), sign) if ok else None)
    return out


def _canon(vec, cmap):
    r = np.zeros_like(vec)
    for i, t in enumerate(cmap):
        if t is not None and vec[i] != 0:
            r[t[0]] += t[1] * vec[i]
    return r


@lru_cache(maxsize=None)
def _shape(letters, segs, groups):
    t = _tree([tuple(g) for g in groups])
    n = len(letters)
    asg = _assignments(t, segs)
    exprs = [_expr(t, letters, lab, segs) for lab in asg]
    cmap = _canon_map(letters, groups)
    Bm = np.array([_canon(_tensor(t, segs, lab, n), cmap) for lab in asg]).T      # (2^n, k)
    keep = [k for k in range(Bm.shape[1]) if np.max(np.abs(Bm[:, k])) > 1e-12]  # drop null trees
    exprs = [exprs[k] for k in keep]
    Bm = Bm[:, keep]
    pinv = np.linalg.pinv(Bm) if Bm.size else np.zeros((0, 2 ** n))
    return exprs, Bm, pinv, cmap


def _term_components(op: Op):
    """-> dict key (letters, sites) -> spin-component vector (in block2 m basis)."""
    comps = {}

    def add(ops, v):
        # ops: list of (letter, spin-orbital) in operator order
        so = [(l,) + split(o) for l, o in ops]          # (letter, site, spin)
        order = sorted(range(len(so)), key=lambda i: so[i][1])     # stable
        # fermion sign of permutation
        perm = list(order)
        sign = 1
        seen = [False] * len(perm)
        for i in range(len(perm)):
            if not seen[i]:
                j, L = i, 0
                while not seen[j]:
                    seen[j] = True; j = perm[j]; L += 1
                if L % 2 == 0:
                    sign = -sign
        sso = [so[i] for i in order]
        letters = tuple(x[0] for x in sso)
        sites = tuple(x[1] for x in sso)
        n = len(sso)
        idx = 0
        f = 1.0
        for i, (l, p, sp) in enumerate(sso):
            if l == "C":
                bit = 0 if sp == 0 else 1
            else:
                bit, f = (1, f) if sp == 0 else (0, -f)     # c_up = D_{-1/2}, c_dn = -D_{+1/2}
            idx |= bit << (n - 1 - i)
        key = (letters, sites)
        vec = comps.get(key)
        if vec is None:
            vec = comps[key] = np.zeros(2 ** n)
        vec[idx] += sign * f * v

    for (a, b), v in op.one.items():
        add([("C", a), ("D", b)], v)
    for (a, b, c, d), v in op.two.items():
        add([("C", a), ("C", b), ("D", c), ("D", d)], v)
    return comps


def build_mpo(d, op: Op, *, name="op", cutoff=1e-14, tol=1e-11, iprint=0, return_report=False):
    """MPO of an SU(2)_A x SU(2)_B scalar four-flavour operator (generic, gated)."""
    from pyblock2.driver.core import MPOAlgorithmTypes

    comps = _term_components(op.pruned(1e-15))
    terms = {}
    worst = 0.0
    for (letters, sites), vec in comps.items():
        if np.max(np.abs(vec)) < cutoff:
            continue
        segs = tuple(seg_of(p) for p in sites)
        groups, cur = [], [0]
        for i in range(1, len(sites)):
            if sites[i] == sites[i - 1]:
                cur.append(i)
            else:
                groups.append(tuple(cur)); cur = [i]
        groups.append(tuple(cur))
        exprs, Bm, pinv, cmap = _shape(letters, segs, tuple(groups))
        vec = _canon(vec, cmap)
        if np.max(np.abs(vec)) < cutoff:
            continue
        c = pinv @ vec
        res = np.max(np.abs(Bm @ c - vec)) if len(exprs) else np.max(np.abs(vec))
        worst = max(worst, res / max(1.0, np.max(np.abs(vec))))
        if res > tol * max(1.0, np.max(np.abs(vec))):
            raise ValueError(f"{name}: term {letters} {sites} not an SU(2)_A x SU(2)_B scalar (residual {res:.2e})")
        for e, cv in zip(exprs, c):
            if abs(cv) > cutoff:
                lst = terms.setdefault(e, ([], []))
                lst[0].append(float(cv)); lst[1].append(list(sites))
    b = d.expr_builder()
    if op.const != 0:
        b.add_const(op.const)
    nterm = 0
    for e, (vals, idxs) in terms.items():
        b.add_terms(e, vals, idxs, cutoff=0.0)
        nterm += len(vals)
    mpo = d.get_mpo(b.finalize(adjust_order=False), algo_type=MPOAlgorithmTypes.FastBipartite, iprint=iprint)
    rep = dict(name=name, gate_residual=worst, n_terms=nterm, n_exprs=len(terms))
    return (mpo, rep) if return_report else mpo
