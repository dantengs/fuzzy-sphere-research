"""Independent blind Ising v2 replay. Source-only review, no numerical runs."""

import os

os.environ["OPENBLAS_CORETYPE"] = "Haswell"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from collections import Counter
from math import ceil, sqrt

import numpy as np
from scipy import linalg, sparse


WIDTH = (3, 2, 2)
SECTORS = ((0, 1), (0, -1), (2, 1))
SEEDS = (1783926041, 3076419853)
SCALE = 1 << 52
DRAWS = 1 << 18
BLOCKS = 256
R = np.longdouble


def _require(ok):
    if not ok:
        raise ValueError("Independent Ising replay failed")


def _same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    _require(a.shape == b.shape)
    _require(np.isfinite(a).all() and np.isfinite(b).all())
    _require(np.allclose(a, b, atol=2e-9, rtol=2e-9))


def _metadata(a, b):
    _require(type(a) is type(b))
    if type(b) is dict:
        _require(a.keys() == b.keys())
        for k in b:
            _metadata(a[k], b[k])
    elif type(b) is list:
        _require(len(a) == len(b))
        for x, y in zip(a, b):
            _metadata(x, y)
    else:
        _require(a == b)


def _archive(data, shapes):
    _require(set(data) == set(shapes))
    for name, shape in shapes.items():
        x = data[name]
        dtype = np.float64
        if name == "keys" or name.startswith("edge"):
            dtype = np.uint64
        elif name.startswith("count"):
            dtype = np.uint32
        _require(type(x) is np.ndarray)
        _require(x.dtype == np.dtype(dtype) and x.shape == shape)
        _require(np.isfinite(x).all())


def _basis(n):
    up = sum(1 << (2 * i) for i in range(n))
    down = up << 1
    words = []
    weights = Counter()
    for w in range(1 << (2 * n)):
        if bin(w).count("1") != n:
            continue
        m = sum(i * bin(((w >> (2 * i)) & 3)).count("1")
                for i in range(n)) - n * (n - 1) // 2
        parity = 1 - 2 * (bin((w & down)).count("1") % 2)
        weights[m, parity] += 1
        if m == 0:
            words.append(w)
    dims = [weights[l, p] - weights[l + 1, p] for l, p in SECTORS]
    layers = np.array([bin((w & (w >> 1) & up)).count("1")
                       for w in words])
    return words, dims, layers


def _operators(n, words, layers):
    m = len(words)
    loc = {w: j for j, w in enumerate(words)}
    x = np.zeros((m, m))
    a = np.zeros_like(x)
    spin = np.empty((m, n))
    rows, cols, values = [], [], []
    hops = []
    for j, w in enumerate(words):
        exchanged = 0
        for i in range(n):
            p = 2 * i
            pair = (w >> p) & 3
            spin[j, i] = (pair & 1) - (pair >> 1)
            exchanged |= ((pair >> 1) | ((pair & 1) << 1)) << p
            if pair in (1, 2):
                a[loc[w ^ (3 << p)], j] = -3.16
            if i == n - 1:
                continue
            for k in (p, p + 1):
                if (w >> k) & 1 and not ((w >> (k + 2)) & 1):
                    target = w ^ (5 << k)
                    sign = 1 - 2 * ((w >> (k + 1)) & 1)
                    rows.append(target)
                    cols.append(j)
                    values.append(sign * sqrt((i + 1) * (n - 1 - i)))
                    hops.append((sign*(n-1-i), sign*(i+1)))
        x[loc[exchanged], j] = 1 - 2 * int(layers[j] % 2)
    raising = sparse.csr_matrix(
        (values, (rows, cols)), shape=(1 << (2 * n), m)
    )
    l2 = (raising.T @ raising).toarray()
    # Reverse the integer similarity, polynomial order and modulus pair.
    r, s = np.asarray(hops, dtype=np.int64).T
    K = (sparse.csr_matrix((s, (cols, rows)), shape=raising.T.shape)
         @ sparse.csr_matrix((r, (rows, cols)), shape=raising.shape))
    keep = []
    for ell, p in SECTORS:
        ok = np.zeros(m, dtype=bool)
        for mod in (2**49-1, 2**49+1):
            b = np.eye(m, dtype=np.int64) + p*x.astype(np.int64)
            for j in range(n*n//4, -1, -1):
                if j != ell:
                    b = (K @ b - j*(j+1)*b) % mod
            ok |= b.diagonal() != 0
        keep.append(ok)
    d = spin.sum(axis=1)
    s = (n - 1) / 2
    q = spin @ (3 * (np.arange(n) - s) ** 2 - s * (s + 1))
    f = (layers == 0).astype(float) * 2.0 ** (-n / 2)
    u = np.cos(np.arange(1, m + 1, dtype=float))
    _same(a @ f, -3.16 * n * f)
    _same(x @ f, f)
    seeds = (
        np.column_stack((f, (d * d - n) * f, u)),
        np.column_stack((d * f, u)),
        np.column_stack((q * d * f, u)),
    )
    return a, x, l2, d, seeds, keep


def _qr(z):
    q, r = linalg.qr(z, mode="economic")
    diag = np.diag(r)
    _require(abs(diag).min() >= 1e-10 * abs(diag).max())
    _require(np.all(diag != 0))
    q *= np.sign(diag)
    _require(linalg.norm(q.T @ q - np.eye(q.shape[1])) <= 1e-9)
    return q


def _coordinates(energy):
    e = np.asarray(energy, dtype=float)
    _require(e.shape == (4,) and np.isfinite(e).all())
    gaps = e[1:] - e[0]
    _require(np.all(gaps > 0))
    result = np.concatenate((e, gaps, 3 * gaps[:2] / gaps[2]))
    _require(np.isfinite(result).all())
    return result.tolist()


def _roots(spectra):
    return _coordinates([spectra[0][0], spectra[1][0],
                         spectra[0][1], spectra[2][0]])


def _propagation(n, tr, sm, ed, dims, seeds, x, l2):
    lam = 9.5 * (n * n // 4) + 6.32 * n + 1
    steps = [ceil(1.5 * lam), ceil(2.5 * lam)]
    spans = [[], []]
    ranks = [[], []]
    spectra = [[], []]
    exact = []
    h = sparse.csr_matrix(ed["H"])
    joint, vectors = linalg.eigh(l2 + 0.5 * x)
    for c, (ell, parity) in enumerate(SECTORS):
        target = ell * (ell + 1)
        mask = np.abs(joint - (target + 0.5 * parity)) <= 1e-9
        u = vectors[:, mask]
        width = WIDTH[c]
        _require(u.shape[1] == dims[c] >= width)
        if n >= 7:
            _require(dims[c] > width)
        _same(u.T @ u, np.eye(dims[c]))
        lx = l2 @ u - target * u
        xx = x @ u - parity * u
        _require(linalg.norm(lx) <= 1e-9)
        _require(linalg.norm(xx) <= 1e-9)
        hu = h @ u
        k = u.T @ hu
        _same(k, k.T)
        _same(hu, u @ k)
        z = _qr(u.T @ seeds[c])
        history = []
        for t in range(steps[1] + 1):
            if t:
                z = _qr(z - (k @ z + 3.16 * n * z) / lam)
            _require(linalg.norm(lx @ z) <= 1e-9)
            _require(linalg.norm(xx @ z) <= 1e-9)
            history.append(z)
            if t not in steps:
                continue
            d = steps.index(t)
            sv = linalg.svdvals(np.concatenate(history, axis=1))
            span = int(np.count_nonzero(sv > 1e-9 * sv[0]))
            _require(width <= span <= dims[c])
            spans[d].append(span)
            name = f"q{d}{c}"
            q = tr[name]
            _same(q, sm[name])
            expected = u @ z
            for actual in (q, sm[name]):
                _same(actual, expected)
                _require(linalg.norm(actual.T @ actual -
                                     np.eye(width)) <= 1e-9)
                _require(linalg.norm(l2 @ actual -
                                     target * actual) <= 1e-9)
                _require(linalg.norm(x @ actual -
                                     parity * actual) <= 1e-9)
            rank = int(np.count_nonzero(linalg.svdvals(q) > 1e-10))
            _require(rank == width)
            ranks[d].append(rank)
            gram = q.T @ q
            insertion = q.T @ (h @ q)
            _same(insertion, insertion.T)
            spectra[d].append(linalg.eigvalsh(insertion, gram))
        exact.append(linalg.eigvalsh(k))
    _same(_roots(exact), _coordinates(ed["energy"]))
    meta = dict(n=n, steps=steps, dims=dims, ranks=ranks, spans=spans)
    return meta, [_roots(s) for s in spectra]


def _grid(masses, ix):
    mixture = np.zeros(len(ix), dtype=R)
    active = 0
    for mass in masses:
        v = mass[ix]
        norm = v.sum(dtype=R)
        if norm > 0:
            mixture += v / norm
            active += 1
    size = len(ix)
    if active:
        probability = R(1) / (5 * size) + R(4) * mixture / (5 * active)
    else:
        probability = np.ones(size, dtype=R) / size
    _require(np.all(probability > 0))
    _require(abs(probability.sum(dtype=R) - 1) < 1e-13)
    edge = np.rint(np.cumsum(probability, dtype=R) * SCALE).astype(np.uint64)
    edge[-1] = SCALE
    _require(edge[0] > 0 and np.all(edge[1:] > edge[:-1]))
    return edge


def _counts(n, level, edge, counts):
    _require(np.all(counts.sum(axis=2, dtype=np.uint64) == DRAWS))
    for stream in range(2):
        for i, seed in enumerate(SEEDS):
            for block in range(128):
                seq = np.random.SeedSequence([seed, n, level, block, stream])
                bitgen = np.random.PCG64DXSM(seq)
                # The power-of-two bounded uint64 draw uses the high 52 bits.
                tickets = bitgen.random_raw(DRAWS) >> 12
                bins = np.searchsorted(edge, tickets, side="right")
                observed = np.bincount(bins, minlength=len(edge))
                _require(np.array_equal(observed,
                                        counts[stream, 128 * i + block]))


def _measurements(n, tr, ed, a, groups, keep):
    _require(np.finfo(R).nmant + 1 >= 64)
    h = sparse.csr_matrix(ed["H"])
    field = sparse.csr_matrix(a)
    blocks = {}
    columns = {}
    masses = []
    for d in range(2):
        for c, width in enumerate(WIDTH):
            q = tr[f"q{d}{c}"]
            aq = field @ q
            columns[d, c] = (q, aq, h @ q - aq)
            qr = q.astype(R)
            qr[~keep[c]] = 0
            masses.append(np.sum(qr * qr, axis=1, dtype=R))
            blocks[d, c] = np.zeros((BLOCKS, 3, width, width))
    for level, ix in groups.items():
        edge = _grid(masses, ix)
        _require(np.array_equal(edge, tr[f"edge{level}"]))
        counts = tr[f"count{level}"]
        _counts(n, level, edge, counts)
        lengths = np.diff(edge, prepend=np.uint64(0))
        weights = counts.astype(float) * (SCALE / DRAWS) / lengths
        for key, cols in columns.items():
            left = cols[0][ix]
            width = left.shape[1]
            for j, col in enumerate(cols):
                terms = left[:, :, None] * col[ix, None, :]
                means = weights[int(j == 2)] @ terms.reshape(len(ix), -1)
                means = means.reshape(BLOCKS, width, width)
                blocks[key][:, j] += (means + means.swapaxes(-1, -2)) * 0.5
    for (d, c), expected in blocks.items():
        actual = tr[f"b{d}{c}"]
        _same(actual, actual.swapaxes(-1, -2))
        _same(actual, expected)


def replay(n, tr, sm, ed, trial, total):
    _require(type(n) is int and 4 <= n <= 8)
    words, dims, layers = _basis(n)
    m = len(words)
    groups = {int(l): np.flatnonzero(layers == l) for l in np.unique(layers)}
    base = dict(keys=(m,), H=(m, m), X=(m, m), L2=(m, m))
    _archive(ed, dict(base, energy=(4,)))
    common = dict(base, A=(m, m))
    sample = {}
    for d in range(2):
        for c, width in enumerate(WIDTH):
            common[f"q{d}{c}"] = (m, width)
            sample[f"b{d}{c}"] = (BLOCKS, 3, width, width)
    for level, ix in groups.items():
        sample[f"edge{level}"] = (len(ix),)
        sample[f"count{level}"] = (2, BLOCKS, len(ix))
    _archive(sm, common)
    _archive(tr, {**common, **sample})
    keys = np.asarray(words, dtype=np.uint64)
    a, x, l2, spin, seeds, keep = _operators(n, words, layers)
    for data in (tr, sm, ed):
        _require(np.array_equal(data["keys"], keys))
        _same(data["H"], data["H"].T)
        _same(data["H"], ed["H"])
        _same(data["X"], x)
        _same(data["L2"], l2)
        if data is not ed:
            _same(data["A"], a)
        forbidden = spin[:, None] != spin[None, :]
        _same(data["H"][forbidden], a[forbidden])
    for name in ("H", "X", "L2", "A"):
        _same(tr[name], sm[name])
    meta, values = _propagation(n, tr, sm, ed, dims, seeds, x, l2)
    _metadata(trial, meta)
    _require(type(total) is dict and set(total) == set(meta) | {"values"})
    _metadata({k: total[k] for k in meta}, meta)
    v = total["values"]
    _require(type(v) is list and len(v) == 2)
    _require(all(type(row) is list and len(row) == 9
                 and all(type(z) is float for z in row) for row in v))
    _same(v, values)
    _measurements(n, tr, ed, a, groups, keep)
    return _coordinates(ed["energy"])
