"""direct_control.py -- independent, sealed small-N controls.

No spectral data, ED eigenvectors, Monte Carlo results or historical inputs.
The independent construction uses Jordan-Wigner matrices, explicit pair
annihilators, finite shell quadrature and exterior-power flavor rotations.

run(label, out) writes raw.npz and audit.json before raising on failed checks.
recheck(label, out, audit_sha256=None) validates retained numerical evidence
without repeating the physical construction.
"""

import hashlib
import itertools
import json
import math
import os
import platform
from bisect import bisect_right
from pathlib import Path

import numba
import numpy as np
import scipy
import scipy.sparse as sp

import direct
import states


TOL = 1.e-10
GRID = 1 << 53
LABELS = {"dc3": 3, "dc4": 4}
PROBE_SEED = 735019
PROBE_COUNT = 64
VERSION = "direct-control/1"


def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _sources():
    paths = {
        "control": Path(__file__),
        "direct": Path(direct.__file__),
        "states": Path(states.__file__),
        "config": Path(direct.__file__).with_name("direct.json"),
    }
    return {k: _sha(p) for k, p in paths.items()}


def _numeric(x):
    a = np.asarray(x)
    if a.dtype.kind in "biu":
        return a.astype(np.int64)
    if a.dtype.kind == "f":
        return a.astype(np.float64)
    if a.dtype.kind == "c":
        return np.stack((a.real, a.imag), axis=-1).astype(np.float64)
    raise TypeError("non-numeric evidence")


def _verdict(a, b, mode):
    if a.shape != b.shape:
        return {"ok": False, "shape_mismatch": True}
    if mode == "complex":
        a = a[..., 0] + 1j * a[..., 1]
        b = b[..., 0] + 1j * b[..., 1]
    finite = np.isfinite(a) & np.isfinite(b)
    if mode == "exact":
        good = finite & (a == b)
    else:
        good = finite & (np.abs(a - b) <= TOL * np.maximum(1., np.abs(b)))
    bad = np.flatnonzero(~good)
    return {
        "ok": not len(bad),
        "count": int(np.size(good)),
        "mismatches": int(len(bad)),
        "first_flat_index": int(bad[0]) if len(bad) else None,
    }


def _checker(raw, meta):
    def check(name, actual, reference, exact=False):
        if name in meta["checks"]:
            raise ValueError("duplicate check")
        a, b = np.asarray(actual), np.asarray(reference)
        complex_pair = np.iscomplexobj(a) or np.iscomplexobj(b)
        if complex_pair:
            a = a.astype(complex)
            b = b.astype(complex)
        mode = "exact" if exact else ("complex" if complex_pair else "float")
        a, b = _numeric(a), _numeric(b)
        raw[name + "_got"] = a
        raw[name + "_ref"] = b
        meta["checks"][name] = dict(mode=mode, **_verdict(a, b, mode))
    return check


def _car(n):
    """All particle numbers for intermediate states, M=0 for outer columns."""
    m = 4 * n
    dim = 1 << m
    labels = np.arange(dim, dtype=np.int64)
    occ = ((labels[:, None] >> np.arange(m)) & 1).astype(np.int64)
    mz = np.repeat(2 * np.arange(n) - n + 1, 4)
    select = (occ.sum(1) == 2 * n) & (occ @ mz == 0)
    basis = labels[select]
    ann = []
    phase = np.ones(dim)
    for i in range(m):
        col = labels[occ[:, i] == 1]
        ann.append(sp.csr_matrix(
            (phase[col], (col - (1 << i), col)), shape=(dim, dim)
        ))
        phase *= 1 - 2 * occ[:, i]
    minus = [a[:, basis].tocsr() for a in ann]
    plus = [a.T[:, basis].tocsr() for a in ann]

    def one(t, unrestricted=False):
        out = None
        for i, j in zip(*np.nonzero(t)):
            left = ann[i].T if unrestricted else minus[i].T
            term = (left @ minus[j]) * t[i, j]
            out = term if out is None else out + term
        return out.tocsr()

    dim0 = len(basis)
    h = sp.csr_matrix((dim0, dim0))
    graph = h.copy()
    ta, tb = h.copy(), h.copy()
    terms = []
    for t in range(2 * n - 1):
        p = None
        pd = None
        for f, g in itertools.combinations(range(4), 2):
            d = None
            e = None
            for r in range(n):
                s = t - r
                if not 0 <= s < n:
                    continue
                u = math.sqrt(
                    math.comb(n - 1, r) * math.comb(n - 1, s)
                    / math.comb(2 * n - 2, t)
                )
                i, j = 4 * r + f, 4 * s + g
                z = (ann[j] @ minus[i]) * u
                d = z if d is None else d + z
                if (f, g) in ((0, 3), (1, 2)):
                    z = (ann[i].T @ plus[j]) * u
                    e = z if e is None else e + z
            h = h + 2 * (d.T @ d)
            graph = graph + abs(d).T @ abs(d)
            if e is not None:
                p = d if p is None else p + d
                pd = e if pd is None else pd + e
        a, b = p.T @ p, pd.T @ pd
        h = h - a
        graph = graph + abs(p).T @ abs(p)
        q = (3 * (t - n + 1)**2 - n * (n - 1)) / (2 * n * (n - 1))
        ta, tb = ta + q * a, tb + q * b
        terms.append((a.tocsr(), b.tocsr()))
    c = h / (2 * n - 1) - sp.eye(dim0, format="csr")
    return basis, occ[select], one, c.tocsr(), ta, tb, graph, terms


def _angles():
    x, w = np.polynomial.legendre.leggauss(8)
    return x, .75 * (1 - x * x) * w


def _shell(n, digits):
    """S4 quadrature. The two complex phases are integrated independently."""
    x, w = _angles()
    z, v = np.polynomial.legendre.leggauss(4)
    roots = np.exp(2j * np.pi * np.arange(n + 1) / (n + 1))
    ans = np.zeros((2, len(digits)), complex)
    for xx, ww in zip(x, w):
        y = (1 + xx) / 2
        for zz, vv in zip((z + 1) / 2, v / 2):
            for ra, rb in itertools.product(roots, repeat=2):
                a = math.sqrt(y * (1 - y) * zz) * ra
                b = math.sqrt(y * (1 - y) * (1 - zz)) * rb
                local = np.zeros(16, complex)
                local[[9, 6, 3, 12, 5, 10]] = [
                    y, 1 - y, a, -a.conjugate(), b, b.conjugate()
                ]
                vec = local[digits].prod(1) * (ww * vv / (n + 1)**2)
                ans[0] += vec
                ans[1] += xx * vec
    return ans


def _rotation(digits, x):
    """Canonical exterior minors, including empty and fully occupied shells."""
    c = math.sqrt((1 + x) / 2)
    s = math.sqrt((1 - x) / 2)
    r = np.kron(np.array([[c, s], [-s, c]]), np.eye(2))
    modes = [tuple(j for j in range(4) if k & (1 << j)) for k in range(16)]
    local = np.zeros((16, 16))
    for i, a in enumerate(modes):
        for j, b in enumerate(modes):
            if len(a) == len(b):
                local[i, j] = np.linalg.det(r[np.ix_(a, b)]) if a else 1.
    out = np.ones((len(digits), len(digits)))
    for d in digits.T:
        out *= local[d[:, None], d[None, :]]
    return out


def _key(n, bits):
    """Permutation parity from an explicitly ordered list of occupied modes."""
    trits, singles = [], []
    phase = 1
    for j in range(n):
        occ = [i for i in range(4) if bits & (1 << (4 * j + i))]
        ordered = []
        for pair in ((0, 2), (3, 1)):
            members = sorted(set(occ).intersection(pair))
            trits.append(str(len(members)))
            singles.append(str(int(members == [pair[1]])))
            ordered.extend(members)
            if members == [2]:
                phase = -phase
        for i, k in itertools.combinations(ordered, 2):
            if i > k:
                phase = -phase
    return int("".join(trits), 3) * 4**n + int("".join(singles), 2), phase


def _powers(c, v, count=3):
    columns = [v]
    for _ in range(1, count):
        columns.append(c @ columns[-1])
    return np.column_stack(columns)


def _symmetry(n, basis, occ, one, seeds, generators, check):
    norm = np.linalg.norm(seeds, axis=0)
    check("seed_nonzero", norm > 0, np.ones(4, int), True)
    z = seeds / norm
    up = occ.reshape(len(basis), n, 4)[:, :, :2].sum((1, 2)) - n
    even = occ[:, ::2].sum(1) - n
    check("neutral_up", up[:, None] * z, np.zeros_like(z))
    check("neutral_even", even[:, None] * z, np.zeros_like(z))

    ladder = np.diag(np.sqrt(np.arange(1, n) * np.arange(n - 1, 0, -1)), -1)
    lp = one(np.kron(ladder, np.eye(4)), True)
    angular = lp.T @ (lp @ z)
    ell = np.array([0, 1, 0, 2])
    check("orbital_L2", angular, z * (ell * (ell + 1)))

    casimir = np.zeros_like(z, complex)
    for g in generators:
        op = one(np.kron(np.eye(n), g))
        casimir += op.conj().T @ (op @ z) / 8
    check("flavor_C2", casimir, z * [0, 3, 2, 0])

    # Reversed orbital and flavor indices. Annihilation on the filled
    # state proceeds in decreasing target order, giving a fixed prefix sign.
    k = np.arange(4 * n)
    j = 4 * n - 1 - k
    local = (-1.)**(j + n - 1 - k // 4) * np.where(k % 4 < 2, 1, -1)
    image = (1 << (4 * n)) - 1 - occ @ (1 << j)
    perm = np.searchsorted(basis, image)
    check("ph_image", basis[perm], image, True)
    sign = np.where(occ == 1, local, 1).prod(1)
    pz = np.empty_like(z)
    pz[perm] = sign[:, None] * z
    vac_phase = np.sign(z[:, 0] @ pz[:, 0])
    check("ph_vacuum_phase", abs(vac_phase), 1, True)
    check("physical_parity", pz * vac_phase * (-1.)**ell,
          z * [1, 1, -1, 1])


def _physics(n, raw, check):
    basis, occ, one, c, ta, tb, graph, terms = _car(n)
    raw["basis"] = basis
    for name, matrix in (("C", c), ("TdagP", ta), ("TPdag", tb)):
        z = matrix.tocoo()
        raw[name + "_ij"] = np.stack((z.row, z.col)).astype(np.int64)
        raw[name + "_data"] = z.data
        diff = (matrix - matrix.T).tocsr()
        check(name + "_symmetric", diff.data, np.zeros_like(diff.data))

    digits = (basis[:, None] >> (4 * np.arange(n))) & 15
    pole = np.all(digits == 9, axis=1).astype(float)
    check("unique_pole", pole.sum(), 1, True)
    a, ax = _shell(n, digits)
    check("shell_imaginary", np.stack((a.imag, ax.imag)),
          np.zeros((2, len(basis))))
    a = a.real
    check("original_shell", np.array([states.shell(n, int(b)) for b in basis]), a)
    check("shell_norm", a @ a, 6 / ((n + 2) * (n + 3)))

    m = np.arange(n) - (n - 1) / 2
    spin = occ.reshape(len(basis), n, 4)[:, :, :2].sum((1, 2)) - n
    j = a * (occ @ np.kron(m, [1, 1, -1, -1]))
    phi = a * (occ @ np.tile([1, -1, -1, 1], n))
    check("phi_projection", 2 * (n + 4) * ax, phi)

    for i, (left, right) in enumerate(terms):
        check("stress_order_pole_" + str(i), left @ pole, right @ pole)
        check("stress_order_shell_" + str(i), left @ a, right @ a)
    stress = (ta + tb) @ a
    tf = (ta + tb) @ pole
    check("stress_pole_diagonal", pole @ tf, 0.)
    check("stress_both_orders", tf, 2 * (ta @ pole))
    check("pole_shift", pole @ (c @ pole), 0.)

    ident = np.eye(2)
    x = np.array([[0., 1.], [1., 0.]])
    y = np.array([[0., -1j], [1j, 0.]])
    z = np.diag([1., -1.])
    omega = np.kron(1j * y, x)
    pauli = (ident, x, y, z)
    generators = []
    for g1, g2 in itertools.product(pauli, repeat=2):
        g = np.kron(g1, g2)
        if np.array_equal(g @ omega + omega @ g.T, np.zeros((4, 4))):
            generators.append(g)
    check("generator_count", len(generators), 10, True)
    gram = np.array([[np.trace(g @ h) for h in generators] for g in generators])
    check("generator_metric", gram, 4 * np.eye(10))

    seeds = np.column_stack((a, j, phi, stress))
    raw["seeds_vac_J_phi_T"] = seeds
    _symmetry(n, basis, occ, one, seeds, generators, check)
    jx = one(np.kron(np.diag(m), np.kron(x, ident))) @ pole
    jall = one(np.kron(np.eye(n), np.kron(x, ident))) @ pole
    jp = one(np.kron(np.diag(m), np.kron(y, ident))) @ pole
    check("parallel_phase", jp, -1j * spin * jx)

    cc = _powers(c, jx)
    check("parallel_charge_conservation", _powers(c, jp),
          -1j * spin[:, None] * cc)

    ops = [one(np.kron(np.diag(m), g)) for g in generators]
    left = [_powers(c, op @ pole) for op in ops]
    tangent = [not np.array_equal(g @ np.kron(z, z), np.kron(z, z) @ g)
               for g in generators]
    check("tangent_count", sum(tangent), 4, True)
    for i, flag in enumerate(tangent):
        if not flag:
            check("stabilizer_" + str(i), left[i], np.zeros_like(left[i]))

    w0 = np.zeros((len(basis), len(basis)))
    w1 = np.zeros_like(w0)
    trace = np.zeros((3, 3), complex)
    nodes, weights = _angles()
    for t, (xx, ww) in enumerate(zip(nodes, weights)):
        r = _rotation(digits, xx)
        w0 += ww * r
        w1 += ww * xx * r
        rot = sp.csr_matrix(r)
        rotated = rot @ pole
        check("rotation_norm_" + str(t), rotated @ rotated, 1.)
        for i, (op, l, g) in enumerate(zip(ops, left, generators)):
            right = _powers(c, op @ rotated)
            trace += ww * (l.conj().T @ right) / 10
            if tangent[i]:
                factor = 1. if np.array_equal(g, np.kron(y, ident)) else xx
                check("pullback_%d_%d" % (t, i), right, factor * (rot @ l))

    jcols = _powers(c, j)
    check("ten_generator_trace", trace, jcols.T @ jcols)
    check("current_reduction",
          cc.T @ ((spin[:, None] * spin[None, :] * w0 + 3 * w1) / 10) @ cc,
          trace)

    k = direct.kernel(n)
    numeric = np.zeros_like(k)
    for d in range(n + 1):
        for h in range(n - d + 1):
            u = (1 + nodes) / 2
            f = u**(n - d - h) * (1 - u)**h
            numeric[d, h] = [weights @ f, weights @ (nodes * f)]
    check("beta_table", k, numeric)

    scalar = np.column_stack((_powers(c, pole), _powers(c, tf, 2)))
    target = [
        (_powers(c, a), _powers(c, phi), _powers(c, stress, 2)),
        (jcols,),
    ]
    for current, cols, initial in ((False, scalar, pole), (True, cc, jall)):
        _family(n, current, basis, spin, graph, cols, initial,
                target[int(current)], w0, w1, raw, check)


def _sampling(env, rows, level, expected, prefix, raw, check):
    n, current, keys, v = env[:4]
    name = prefix + str(level)
    if not len(rows):
        check(name + "_nonempty", 0, 1, True)
        return
    p = np.zeros(len(rows))
    independent = []
    for col in v[rows].T:
        squares = np.square(col.copy())
        s = squares.sum()
        if s > 0:
            p += squares / s
            independent.append(squares / math.fsum(squares))
    if not independent:
        check(name + "_active", 0, 1, True)
        return
    ideal = .98 * np.mean(independent, axis=0) + .02 / len(rows)
    p *= .98 / p.sum()
    p += .02 / len(rows)
    cum = list(itertools.accumulate(map(float, p)))
    ticks = np.array([math.ceil(q / cum[-1] * GRID) for q in cum], np.int64)
    cdf = direct.proposal(env, rows, .02)
    check(name + "_grid", cdf * GRID, ticks, True)
    actual_ticks = np.rint(cdf * GRID).astype(np.int64)
    cells = np.diff(np.r_[np.int64(0), actual_ticks])
    check(name + "_positive", cells > 0, np.ones(len(rows), int), True)
    check(name + "_total", cells.sum(), GRID, True)
    mass = cells / GRID
    check(name + "_mixture", mass, ideal)
    if np.any(cells <= 0):
        return

    actual = direct.contract(*env, rows)
    weighted = actual / mass[:, None, None]
    raw[name + "_weighted"] = weighted
    check(name + "_expectation",
          np.einsum("i,ijk->jk", mass, weighted), expected[rows].sum(0))

    for group in (0, 1):
        tag = name + "_g" + str(group)
        ss = np.random.SeedSequence([PROBE_SEED, n, int(current), level, group])
        rng = np.random.PCG64DXSM(ss)
        grid = (rng.random_raw(PROBE_COUNT) >> np.uint64(11)).astype(np.int64)
        chosen = np.array([bisect_right(ticks, int(u)) for u in grid])
        raw[tag + "_uniform"] = grid
        got = direct.draw(env, rows, cdf, PROBE_SEED, level, group, PROBE_COUNT)
        check(tag + "_keys", got[0], keys[rows[chosen]], True)
        check(tag + "_probability", got[1], mass[chosen], True)
        check(tag + "_inverse", got[2], weighted[chosen])
        check(tag + "_physical", got[2] * got[1][:, None, None],
              expected[rows[chosen]])
        if group == 0:
            again = direct.draw(env, rows, cdf, PROBE_SEED, level, group, PROBE_COUNT)
            check(tag + "_replay", [x.tobytes() == y.tobytes()
                                    for x, y in zip(got, again)], [1, 1, 1], True)


def _family(n, current, basis, spin, graph, cols, initial,
            target, w0, w1, raw, check):
    p = "j" if current else "f"
    bits, v = direct.sparse(n, current)
    raw[p + "_bits"] = bits
    idx = np.searchsorted(basis, bits)
    check(p + "_basis", basis[idx], bits, True)
    check(p + "_unique", len(np.unique(bits)), len(bits), True)
    check(p + "_charge", abs(spin[idx]), np.full(len(idx), int(current)), True)

    # Structural support includes stored zero rows, including the odd-N
    # central current flip. Compare the two sparse expansion frontiers.
    active = cols[:, 0] != 0
    first = (graph @ active) > 0
    second_source = cols[:, 1] != 0
    if not current:
        second_source |= cols[:, 3] != 0
    second = (graph @ second_source) > 0
    support = (initial != 0) | first | second
    check(p + "_support", np.sort(bits), basis[support], True)
    dense = np.zeros_like(cols)
    dense[idx] = v
    check(p + "_all_columns", dense, cols)
    if not current:
        check("stress_sparse", dense[:, 3], cols[:, 3])

    info = [_key(n, int(b)) for b in bits]
    keys, phase = np.asarray(info, np.int64).T
    marker = np.ones((len(bits), 1))
    obs_keys, obs_spin = direct.encode(n, bits.copy(), marker, current)
    check(p + "_packed", obs_keys, keys, True)
    check(p + "_phase", marker[:, 0], phase, True)
    check(p + "_spin", obs_spin, spin[idx], True)

    order = np.argsort(keys)
    ix = idx[order]
    phase = phase[order]
    env = direct.prepare(n, current)
    check(p + "_ordered_keys", env[2], keys[order], True)
    check(p + "_ordered_spin", env[4], spin[ix], True)
    check(p + "_prepared", env[3], cols[ix] * phase[:, None])
    check(p + "_key_injective", np.diff(env[2]) > 0,
          np.ones(len(bits) - 1, int), True)
    ref = cols[ix]
    rows = np.arange(len(ix), dtype=np.int64)
    a, b = w0[np.ix_(ix, ix)], w1[np.ix_(ix, ix)]
    if current:
        kernels = [(np.outer(spin[ix], spin[ix]) * a + 3 * b) / 10]
        blocks = [ref]
    else:
        kernels = [a, 4 * (n + 4)**2 * b / 5, a]
        blocks = [ref[:, :3], ref[:, :3], ref[:, 3:]]

    # Isolate every individual 01 peer kernel with deterministic probes.
    # Canonical phases cancel the solver's encoded basis transformation.
    probe = np.empty((len(rows), len(rows), len(kernels)))
    tmp = np.zeros_like(env[3])
    tmp[:, ::3] = phase[:, None]
    for j in rows:
        tmp[j, 1::3] = phase[j]
        z = direct.contract(*env[:3], tmp, *env[4:], rows)
        probe[:, j, :] = z[:, 0, 1::6]
        tmp[j, 1::3] = 0
    check(p + "_peer_kernel", probe, np.stack(kernels, axis=-1))

    signed, absolute, moments = [], [], []
    for block, kernel, physical in zip(blocks, kernels, target):
        gram = physical.T @ physical
        for i, j in zip(*np.triu_indices(block.shape[1])):
            matrix = block[:, i, None] * kernel * block[None, :, j]
            signed.append(matrix.sum(1))
            absolute.append(abs(matrix).sum(1))
            moments.append(gram[i, j])
    expected = np.stack((np.array(signed).T, np.array(absolute).T), axis=1)
    got = direct.contract(*env, rows)
    check(p + "_all_rows", got, expected)
    check(p + "_moments", got[:, 0].sum(0), moments)
    check(p + "_absolute", got[:, 1].sum(0), expected[:, 1].sum(0))
    offsets = [0] if current else [0, 6]
    for offset in offsets:
        check(p + "_insertion_" + str(offset),
              got[:, 0, offset + 2].sum(), got[:, 0, offset + 3].sum())

    # Classification is defined on actual stored floating-point columns.
    # Check independently against CAR classifications as well.
    groups = direct.strata(env)
    for tag, table in (("stored", env[3]), ("car", ref)):
        category = np.array([
            0 if r[0] != 0 else
            1 if r[1] != 0 or (not current and r[3] != 0) else 2
            for r in table
        ])
        for level, g in enumerate(groups):
            check(p + "_partition_" + tag + str(level),
                  g, np.flatnonzero(category == level), True)
    check(p + "_exhaustive", np.sort(np.concatenate(groups)), rows, True)
    core = groups[0]
    check(p + "_core", direct.contract(*env, core), expected[core])
    for offset in offsets:
        check(p + "_core02_" + str(offset),
              got[core, 0, offset + 2].sum(), moments[offset + 2])
    for level in (1, 2):
        _sampling(env, groups[level], level, expected, p, raw, check)


def _manufactured(raw, check, meta):
    cfg = dict(direct.CFG, groups=64, draws_per_stratum=4)
    m = np.ones(5)
    raw["fixture_rank"] = m
    rank, _, roots, residual = direct.ritz(m, 2, 1., 1.e-9)
    check("rank_loss", [rank, roots is None, residual is None], [1, 1, 1], True)

    m = np.array([1., 0., 1., 0., 0.])
    raw["fixture_negative"] = m
    rank, _, roots, residual = direct.ritz(m, 2, 1., 1.e-9)
    check("negative_rank", rank, 2, True)
    check("negative_roots", roots, [0., 2.])
    check("negative_residual", residual, [-.5, -.5])

    records = {"f0": np.zeros((1, 2, 1))}
    for level in ("1", "2"):
        records["f" + level] = np.ones((64, 4, 2, 1))
    records["f1"][7, 2, :, 0] = 1.e6
    raw["fixture_anchor"] = records["f1"]
    r, report = direct.moment(records, "f", 0, cfg)
    total = records["f1"][:, :, 0, 0].mean(1) + 1
    expected = np.r_[total.mean(), [np.delete(total, i).mean() for i in range(64)]]
    check("anchor_deletions", r, expected)
    check("anchor_flag", "CONCENTRATION" in report["flags"], 1, True)
    check("anchor_group", report["group"], 7, True)
    check("anchor_share", report["max_group_share"], total.max() / total.sum())
    check("anchor_draw", report["max_draw_share"], 1.e6 / 4 / total.sum())
    check("anchor_effective", report["effective_groups"],
          total.sum()**2 / (total @ total))

    short = {"f0": records["f0"], "f1": records["f1"][:-1],
             "f2": records["f2"][:-1]}
    raw["fixture_group_counts"] = _numeric(
        [cfg["groups"], len(short["f1"]), len(short["f2"])]
    )
    check("control_detects_missing", any(
        len(short[k]) != cfg["groups"] for k in ("f1", "f2")
    ), 1, True)
    rejected = False
    try:
        result, _ = direct.moment(short, "f", 0, cfg)
        raw["fixture_short_return"] = _numeric(result)
    except (ArithmeticError, ValueError, IndexError) as exc:
        rejected = True
        meta["missing_exception"] = type(exc).__name__
    meta["moment_accepts_short_strata"] = not rejected
    check("moment_rejects_missing_group", rejected, 1, True)


def run(label, out):
    if label not in LABELS:
        raise ValueError("control label")
    out = Path(out)
    if not out.is_dir() or any(out.iterdir()):
        raise ValueError("empty output directory required")
    n = LABELS[label]
    raw = {}
    meta = {
        "schema": VERSION, "label": label, "n": n,
        "tolerance": TOL, "checks": {}, "status": "RUNNING",
        "probe_seed": PROBE_SEED, "probe_count": PROBE_COUNT,
        "probe_groups": [0, 1], "quadrature": [8, 4, n + 1, n + 1],
        "versions": [platform.python_version(), np.__version__,
                     scipy.__version__, numba.__version__],
        "threads": {k: os.getenv(k) for k in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMBA_NUM_THREADS", "SLURM_CPUS_PER_TASK")},
        "scope": "small-N deterministic controls and manufactured fixtures",
        "complex_storage": "last axis real, imaginary",
        "sources": _sources(),
    }
    check = _checker(raw, meta)
    error = None
    try:
        check("versions", meta["versions"] ==
              ["3.9.25", "2.0.2", "1.13.1", "0.60.0"], 1, True)
        check("threads", all(v in (None, "1") for v in meta["threads"].values()),
              1, True)
        cfg = direct.CFG
        check("configuration", [
            cfg["n"], cfg["g"], cfg["groups"], cfg["draws_per_stratum"],
            cfg["streams"]["dmain"], cfg["streams"]["drep"]
        ], [12, 1, 64, 1536, 4122127301, 4122127302], True)
        check("fixed_thresholds", [
            cfg["uniform_fraction"], cfg["rank_cut"], cfg["roundoff"],
            cfg["max_group_share"], cfg["max_draw_share"]
        ], [.02, 1.e-9, TOL, .10, .02], True)
        _physics(n, raw, check)
        _manufactured(raw, check, meta)
        check("source_stability", _sources() == meta["sources"], 1, True)
        meta["finished_all_stages"] = True
    except BaseException as exc:
        error = exc
        meta["error"] = type(exc).__name__
        meta["finished_all_stages"] = False

    raw = {k: _numeric(v) for k, v in raw.items()}
    meta["nonfinite"] = [k for k, v in raw.items() if not np.isfinite(v).all()]
    meta["failed_checks"] = [
        k for k, v in meta["checks"].items() if not v["ok"]
    ]
    failed = error is not None or bool(meta["nonfinite"] or meta["failed_checks"])
    meta["status"] = "FAILED" if failed else "COMPLETE"
    path = out / "raw.npz"
    np.savez_compressed(path, **raw)
    meta["raw"] = {
        "sha256": _sha(path),
        "arrays": {k: [list(v.shape), v.dtype.str] for k, v in raw.items()},
    }
    (out / "audit.json").write_text(
        json.dumps(meta, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf8",
    )
    if error is not None:
        raise error
    if failed:
        raise ArithmeticError("sealed control invariant failure")


def recheck(label, out, audit_sha256=None):
    """Re-evaluate retained evidence. Supply the independently pinned audit hash."""
    out = Path(out)
    doc = out / "audit.json"
    if audit_sha256 is not None and _sha(doc) != audit_sha256:
        raise ArithmeticError("audit digest")
    meta = json.loads(doc.read_bytes())
    if (meta["schema"] != VERSION or meta["label"] != label
            or meta["n"] != LABELS[label] or meta["tolerance"] != TOL
            or meta["sources"] != _sources()):
        raise ArithmeticError("audit provenance")
    path = out / "raw.npz"
    if _sha(path) != meta["raw"]["sha256"]:
        raise ArithmeticError("raw digest")
    failed, nonfinite = [], []
    with np.load(path, allow_pickle=False) as data:
        if set(data.files) != set(meta["raw"]["arrays"]):
            raise ArithmeticError("array inventory")
        for k in data.files:
            a = data[k]
            if (a.dtype.hasobject or a.dtype.kind not in "if"
                    or [list(a.shape), a.dtype.str] != meta["raw"]["arrays"][k]):
                raise ArithmeticError("array schema")
            if not np.isfinite(a).all():
                nonfinite.append(k)
        for k, record in meta["checks"].items():
            mode = record["mode"]
            if mode not in ("exact", "float", "complex"):
                raise ArithmeticError("comparison mode")
            verdict = _verdict(data[k + "_got"], data[k + "_ref"], mode)
            if dict(mode=mode, **verdict) != record:
                raise ArithmeticError("inconsistent comparison evidence")
            if not verdict["ok"]:
                failed.append(k)
    if (sorted(failed) != sorted(meta["failed_checks"])
            or sorted(nonfinite) != sorted(meta["nonfinite"])):
        raise ArithmeticError("inconsistent failure inventory")
    complete = bool(meta["finished_all_stages"] and not failed and not nonfinite
                    and "error" not in meta)
    if meta["status"] != ("COMPLETE" if complete else "FAILED"):
        raise ArithmeticError("inconsistent status")
    if complete:
        required = {
            "f_all_columns", "j_all_columns", "f_peer_kernel", "j_peer_kernel",
            "f_moments", "j_moments", "ten_generator_trace", "physical_parity",
            "rank_loss", "negative_residual", "anchor_flag",
            "moment_rejects_missing_group", "source_stability",
        }
        if not required.issubset(meta["checks"]):
            raise ArithmeticError("missing controls")
    return {"evidence_verified": True, "controls_passed": complete}
