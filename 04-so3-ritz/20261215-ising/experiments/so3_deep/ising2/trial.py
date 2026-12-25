"""Blind Ising v2 sample producer for the frozen plan at 7ba3712.

The dispatcher confirmed the branch. Source only, without execution or
real-data validation. The worker supplies the v1 measure module and its
import dependencies in the isolated input snapshot.
"""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import ceil, comb, sqrt
from pathlib import Path
import json
import os

os.environ["OPENBLAS_CORETYPE"] = "Haswell"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.linalg import eigh, svdvals
from scipy.sparse import coo_matrix, csr_matrix
from measure import distribution, SCALE


SEEDS = (1783926041, 3076419853)
BLOCKS = 128
DRAWS = 1 << 18
TOTAL = len(SEEDS) * BLOCKS
SECTORS = ((0, 1), (0, -1), (2, 1))
WIDTHS = (3, 2, 2)
QR_TOL = 1.e-10
SYM_TOL = 1.e-9
SPAN_TOL = 1.e-9


def require(ok):
    if not ok:
        raise ArithmeticError("Ising sample integrity failure")


def basis(n):
    return sorted(sum(1 << i for i in a) for a in combinations(range(2*n), n)
                  if sum(i//2 for i in a)*2 == n*(n-1))


def action(n, words):
    where = {w: i for i, w in enumerate(words)}
    pairs = {}
    for t in range(2*n-1):
        labels = [(i, t-i) for i in range(n) if 0 <= t-i < n]
        y = np.array([sqrt(comb(n-1, i)*comb(n-1, j)) for i, j in labels])
        w = y*np.array([i-j for i, j in labels])
        u = 9.5*np.outer(y, y)/(y@y)
        if w@w > 0:
            u += 2*np.outer(w, w)/(w@w)
        for c, (i, j) in enumerate(labels):
            pairs[2*i, 2*j+1] = [
                (2*b+1, 2*a, u[r, c]) for r, (a, b) in enumerate(labels)
            ]
    row, col, data = [], [], []

    def insert(x, moves, a):
        # Rightmost operator acts first. Each step sees the updated word.
        for i, create in moves:
            if bool(x >> i & 1) == create:
                return
            if bin(x & ((1 << i)-1)).count("1") % 2:
                a = -a
            x ^= 1 << i
        row.append(where[x])
        col.append(j)
        data.append(a)

    for j, x in enumerate(words):
        for k in range(2*n):
            if x >> k & 1:
                insert(x, ((k, False), (k ^ 1, True)), -3.16)
        for (k, l), terms in pairs.items():
            if x >> k & 1 and x >> l & 1:
                for b, a, u in terms:
                    insert(x, ((k, False), (l, False),
                               (b, True), (a, True)), u)
    h = coo_matrix((data, (row, col)), shape=(len(words),)*2).tocsr()
    require(np.max(abs((h-h.T).data), initial=0) < 1.e-12)
    return h


def dimensions(n):
    # In the spin-x basis each occupied minus mode contributes one minus sign.
    counts = Counter()
    for occupied in combinations(range(2*n), n):
        m = sum(k//2 for k in occupied) - n*(n-1)//2
        parity = (-1)**sum(k & 1 for k in occupied)
        counts[m, parity] += 1
    return [int(counts[l, x] - counts[l+1, x]) for l, x in SECTORS]


def operators(n, words):
    where = {w: i for i, w in enumerate(words)}
    size = len(words)
    exchange = np.zeros((size, size), dtype=np.float64)
    field = np.zeros_like(exchange)
    layers = np.empty(size, dtype=np.int64)
    raised = {}
    row, col, values = [], [], []
    hops = []

    for j, word in enumerate(words):
        flipped = 0
        doubles = 0
        for i in range(n):
            k = 2*i
            pair = (word >> k) & 3
            flipped |= ((pair & 1) << (k+1)) | ((pair >> 1) << k)
            if pair == 3:
                doubles += 1
            elif pair in (1, 2):
                # Adjacent modes have no intervening occupied creators.
                field[where[word ^ (3 << k)], j] = -3.16

        # Each doubly occupied orbital reverses two creators under X.
        layers[j] = doubles
        exchange[where[flipped], j] = (-1)**doubles

        # L+ maps M=0 into M=1. A hop crosses exactly mode k+1.
        for k in range(2*n-2):
            if (word >> k) & 1 and not ((word >> (k+2)) & 1):
                i = k//2
                target = word ^ (1 << k) ^ (1 << (k+2))
                phase = 1 - 2*((word >> (k+1)) & 1)
                row.append(raised.setdefault(target, len(raised)))
                col.append(j)
                values.append(phase*sqrt((n-1-i)*(i+1)))
                hops.append((phase*(i+1), phase*(n-1-i)))

    plus = coo_matrix(
        (values, (row, col)), shape=(len(raised), size)
    ).tocsr()
    l2 = (plus.T @ plus).toarray()
    # Exact support of the symmetry projector, via conjugate integer ladders.
    r, s = np.asarray(hops, dtype=np.int64).T
    K = (coo_matrix((s, (col, row)), shape=plus.T.shape).tocsr()
         @ coo_matrix((r, (row, col)), shape=plus.shape).tocsr())
    keep = np.zeros((3, size), dtype=bool)
    idx = np.arange(size)
    flip = np.argmax(abs(exchange), axis=0)
    sign = 1 - 2*(layers % 2)
    for mod in (2**48, 2**48-1):
        b = np.eye(size, dtype=np.int64)
        for j in range(1, n*n//4+1):
            if j != 2:
                b = (K @ b - j*(j+1)*b) % mod
        t = (K @ b) % mod
        for c, (ell, p) in enumerate(SECTORS):
            z = t if ell else 6*b-t
            keep[c] |= ((z.diagonal() +
                         p*sign*z[idx, flip]) % mod != 0)

    require(np.array_equal(exchange, exchange.T))
    require(np.all(np.sum(abs(exchange), axis=0) == 1))
    require(np.array_equal(field, field.T))
    require(np.max(abs(l2-l2.T)) <= SYM_TOL)
    return l2, exchange, field, layers, keep


def projectors(l2, exchange, dims):
    # Only symmetry operators enter this eigendecomposition.
    values, vectors = eigh(l2 + 0.5*exchange, driver="evd")
    spaces = []
    for c, (l, parity) in enumerate(SECTORS):
        target = l*(l+1) + 0.5*parity
        mask = abs(values-target) <= SYM_TOL
        require(int(mask.sum()) == dims[c])
        u = np.ascontiguousarray(vectors[:, mask])
        require(np.linalg.norm(u.T @ u - np.eye(dims[c])) <= SYM_TOL)
        require(np.linalg.norm(l2 @ u - l*(l+1)*u) <= SYM_TOL)
        require(np.linalg.norm(exchange @ u - parity*u) <= SYM_TOL)
        spaces.append(u)
    return spaces


def starting_columns(n, words):
    density = np.array([
        [((w >> (2*i)) & 1) - ((w >> (2*i+1)) & 1)
         for i in range(n)] for w in words
    ], dtype=np.float64)
    f = np.prod(abs(density), axis=1)*2.**(-n/2)
    d = density.sum(axis=1)
    s = (n-1)/2
    quadrupole = density @ (3*(np.arange(n)-s)**2 - s*(s+1))
    generic = np.cos(np.arange(1, len(words)+1, dtype=np.float64))
    return (
        np.column_stack((f, (d*d-n)*f, generic)),
        np.column_stack((d*f, generic)),
        np.column_stack((quadrupole*d*f, generic)),
    )


def projected_qr(columns, u, l2, exchange, channel):
    width = WIDTHS[channel]
    require(columns.shape == (u.shape[0], width))
    projected = u @ (u.T @ columns)
    require(np.isfinite(projected).all())

    q, r = np.linalg.qr(projected, mode="reduced")
    diag = np.diag(r)
    scale = np.max(abs(diag))
    require(np.isfinite(r).all() and scale > 0)
    rank = int(np.count_nonzero(abs(diag) >= QR_TOL*scale))
    require(rank == width)

    # Apply the unique QR sign correction giving positive diagonal R.
    signs = np.where(diag < 0, -1., 1.)
    q = np.ascontiguousarray(q*signs)
    require(np.all(diag*signs > 0))

    l, parity = SECTORS[channel]
    require(np.isfinite(q).all())
    require(np.linalg.norm(q.T @ q - np.eye(width)) <= SYM_TOL)
    require(np.linalg.norm(l2 @ q - l*(l+1)*q) <= SYM_TOL)
    require(np.linalg.norm(exchange @ q - parity*q) <= SYM_TOL)
    return q, rank


def span_rank(history):
    # Direct singular values avoid squaring the span condition number.
    singular = svdvals(np.column_stack(history))
    require(np.isfinite(singular).all() and singular[0] > 0)
    return int(np.count_nonzero(singular > SPAN_TOL*singular[0]))


def propagate(n, words, h, l2, exchange, dims):
    lam = 9.5*(n*n//4) + 6.32*n + 1.
    steps = [ceil(1.5*lam), ceil(2.5*lam)]
    spaces = projectors(l2, exchange, dims)
    initial = starting_columns(n, words)
    ranks = [[0]*3 for _ in steps]
    spans = [[0]*3 for _ in steps]
    blocks = [[None]*3 for _ in steps]

    for c, u in enumerate(spaces):
        require(dims[c] >= WIDTHS[c])
        require(n < 7 or WIDTHS[c] < dims[c])
        q, rank = projected_qr(initial[c], u, l2, exchange, c)

        # History is used exclusively for the cumulative rank diagnostic.
        # Only the current fixed-width block enters the next power step.
        history = [q]
        depth = 0
        for iteration in range(1, steps[-1]+1):
            y = q - (h @ q + (3.16*n)*q)/lam
            q, rank = projected_qr(y, u, l2, exchange, c)
            history.append(q)
            if iteration == steps[depth]:
                blocks[depth][c] = q
                ranks[depth][c] = rank
                spans[depth][c] = span_rank(history)
                require(rank <= spans[depth][c] <= dims[c])
                depth += 1
        require(depth == len(steps))

    row = dict(n=n, steps=steps, dims=dims, ranks=ranks, spans=spans)
    return blocks, row


def sample_counts(n, layer, edge):
    cells = len(edge)
    counts = np.empty((2, TOTAL, cells), dtype=np.uint32)
    for stream in range(2):
        for replica, seed in enumerate(SEEDS):
            for block in range(BLOCKS):
                seq = np.random.SeedSequence(
                    [seed, n, layer, block, stream]
                )
                engine = np.random.Generator(np.random.PCG64DXSM(seq))
                keys = engine.integers(SCALE, size=DRAWS, dtype=np.uint64)
                labels = np.searchsorted(edge, keys, side="right")
                histogram = np.bincount(labels, minlength=cells)
                require(len(histogram) == cells)
                require(int(histogram.sum()) == DRAWS)
                counts[stream, replica*BLOCKS+block] = histogram
    require(np.all(counts.sum(axis=2, dtype=np.uint64) == DRAWS))
    return counts


def sample_weights(n, layers, trials, raw):
    masses = [np.sum(a.astype(np.longdouble)**2, axis=1)
              for a in trials]
    weights = np.zeros((2, TOTAL, len(layers)), dtype=np.longdouble)
    for level in np.unique(layers):
        layer = int(level)
        ix = np.flatnonzero(layers == layer)
        edge = distribution(masses, ix)
        require(edge.dtype == np.uint64 and edge.shape == (len(ix),))
        require(edge[0] > 0 and np.all(edge[1:] > edge[:-1]))
        require(int(edge[-1]) == SCALE)
        counts = sample_counts(n, layer, edge)
        units = np.diff(np.r_[np.uint64(0), edge])
        probability = units.astype(np.longdouble)/SCALE
        require(np.all(probability > 0) and probability.sum() == 1)
        weights[:, :, ix] = counts.astype(np.longdouble)/(DRAWS*probability)
        raw[f"edge{layer}"] = edge
        raw[f"count{layer}"] = counts

    require(np.isfinite(weights).all())
    return weights


def block_means(q, field, interaction, weights):
    size, width = q.shape
    result = np.empty((TOTAL, 3, width, width), dtype=np.float64)
    a = q.astype(np.longdouble)
    for k, (stream, applied) in enumerate((
        (0, q),
        (0, field @ q),
        (1, interaction @ q),
    )):
        b = applied.astype(np.longdouble)
        insertion = a[:, :, None]*b[:, None, :]
        symmetric = (insertion + insertion.swapaxes(1, 2))/2
        # Each stratum contributes its own mean to the full-space sum.
        means = weights[stream] @ symmetric.reshape(size, -1)
        result[:, k] = means.reshape(TOTAL, width, width)

    require(np.isfinite(result).all())
    require(np.array_equal(result, result.swapaxes(-1, -2)))
    return result


def measure(n):
    words = basis(n)
    keys = np.array(words, dtype=np.uint64)
    require(np.all(keys[1:] > keys[:-1]))
    h = action(n, words)
    l2, exchange, field, layers, keep = operators(n, words)
    dims = dimensions(n)
    blocks, row = propagate(n, words, h, l2, exchange, dims)

    raw = dict(keys=keys, H=h.toarray(), L2=l2, X=exchange, A=field)
    trials = []
    for d in range(2):
        for c in range(3):
            a = blocks[d][c]
            raw[f"q{d}{c}"] = a
            trials.append(np.where(keep[c, :, None], a, 0.))

    weights = sample_weights(n, layers, trials, raw)
    sparse_field = csr_matrix(field)
    interaction = h - sparse_field
    for d in range(2):
        for c in range(3):
            raw[f"b{d}{c}"] = block_means(
                blocks[d][c], sparse_field, interaction, weights
            )

    for name, array in raw.items():
        if name == "keys" or name.startswith("edge"):
            require(array.dtype == np.uint64)
        elif name.startswith("count"):
            require(array.dtype == np.uint32)
        else:
            require(array.dtype == np.float64 and np.isfinite(array).all())
    return raw, row


def run(label: str, out: Path):
    case = json.loads(Path(__file__).with_name("cases.json").read_bytes())
    require(isinstance(label, str))
    require(isinstance(case, dict) and set(case) == {"kind", "sizes"})
    require(case["kind"] == "sample")
    require(isinstance(case["sizes"], list) and len(case["sizes"]) == 1)
    n = case["sizes"][0]
    require(type(n) is int and 4 <= n <= 8)
    require(SCALE == 2**52 and TOTAL == 256)
    require(np.finfo(np.longdouble).nmant == 63)

    raw, row = measure(n)
    path = out / "raw.npz"
    with path.open("xb") as fp:
        np.savez_compressed(fp, **raw)

    result = dict(
        schema="ising/2",
        case=case,
        label=label,
        rows=[row],
        measurements=sha256(path.read_bytes()).hexdigest(),
    )
    with (out / "result.json").open("x", encoding="utf-8") as fp:
        json.dump(result, fp, sort_keys=True, allow_nan=False,
                  separators=(",", ":"))
