"""reference.py — Independent blind fuzzy-sphere Ising reference.

Review
------
The ordered up-down interaction has coefficient 2*V_r with no additional
pair-counting factor. Casimir projectors remove CG phase ambiguity.
Exchange acts on the exterior product, including its permutation sign.

F is an even orbital singlet. With d_i = n_iu - n_id, D = sum_i d_i
and Q = sum_i [3*m_i**2 - s*(s+1)]*d_i, D F is an odd scalar and
Q D F is even with ell=2, M=0. These seeds are symmetry-compatible.
Neither target overlap nor Krylov rank is guaranteed. Freeze the depth
convention, rank threshold and missing-root policy before sampling.

Use common stratified rows with their full paired covariance. Compare
against the separately sealed deterministic trial-space sum to isolate
sampling error, then against independently sealed ED for truncation error.

The epsilon and T labels designate finite-N candidates. Ratios are
3*(EX-E0)/(ET-E0), subject to a resolved nonzero denominator.

Static review only. The dispatcher supplied branch confirmation because
local Git access was unavailable. No numerical or real-data validation
was performed. No historical results or external references were used.
"""

from collections import Counter
from itertools import combinations
from operator import index

import os
os.environ["OPENBLAS_CORETYPE"]="Haswell"
import numpy as np


def _require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def _same(a, b):
    """Fixed float64 numerical checks, independent of Python assert flags."""
    a, b = np.asarray(a), np.asarray(b)
    _require(a.shape == b.shape, "Shape mismatch")
    _require(np.isfinite(a).all() and np.isfinite(b).all(),
             "Nonfinite quantity")
    _require(np.allclose(a, b, atol=2e-11, rtol=2e-12),
             "Matrix identity or residual failed")


def _eigh(a):
    _same(a, a.T)
    w, v = np.linalg.eigh(a)
    _same(v.T @ v, np.eye(len(a)))
    _same(a @ v, v * w)
    _require(np.all(np.diff(w) >= 0), "Unsorted eigenvalues")
    return w, v


def _remove(state):
    """Exterior contraction in ascending creator order."""
    for k, p in enumerate(state):
        yield p, state[:k] + state[k + 1:], (-1) ** k


def _word(state):
    return sum(1 << p for p in state)


def exact(n):
    """Return the complete M=0 matrices and four sector-selected energies."""
    n = index(n)
    if n not in (4, 5, 6, 7, 8):
        raise ValueError("Supported orbital counts are 4 through 8")

    modes = range(2 * n)
    zero, one = [], []
    counts = Counter()

    for state in combinations(modes, n):
        m = sum(p // 2 for p in state) - n * (n - 1) // 2

        # Count independently in the x+ / x- single-particle basis.
        parity = (-1) ** sum(p % 2 for p in state)
        counts[m, parity] += 1

        if m == 0:
            zero.append(state)
        elif m == 1:
            one.append(state)

    zero.sort(key=_word)
    keys = np.array([_word(t) for t in zero], dtype=np.uint64)
    _require(np.all(keys[1:] > keys[:-1]), "Invalid Fock ordering")

    d = len(zero)
    eye = np.eye(d)
    loc = {t: k for k, t in enumerate(zero)}
    mid = {t: k for k, t in enumerate(combinations(modes, n - 1))}
    rest = {t: k for k, t in enumerate(combinations(modes, n - 2))}

    def annihilation(states):
        rows = [[] for _ in modes]
        cols = [[] for _ in modes]
        signs = [[] for _ in modes]
        for col, state in enumerate(states):
            for p, tail, sign in _remove(state):
                rows[p].append(mid[tail])
                cols[p].append(col)
                signs[p].append(sign)
        return tuple(
            sparse.csr_matrix(
                (signs[p], (rows[p], cols[p])),
                shape=(len(mid), len(states)), dtype=np.float64
            )
            for p in modes
        )

    from scipy import sparse

    a = annihilation(zero)
    b = annihilation(one)
    flat = sparse.vstack(a, format="csr")
    _same((flat.T @ flat).toarray(), n * eye)

    # One-body transverse field and orbital raising map M=0 -> M=1.
    step = np.arange(1, n)
    ladder = np.sqrt(step * (n - step))
    flip = sum(a[2*i].T @ a[2*i+1] for i in range(n))
    H = -3.16 * (flip + flip.T).toarray()

    raise_m = sum(ladder[p // 2] * (b[p+2].T @ a[p])
                  for p in range(2 * n - 2))
    _require(np.linalg.matrix_rank(raise_m.toarray(), tol=1e-10) == len(one),
             "Orbital raising rank failed")
    L2 = (raise_m.T @ raise_m).toarray()

    # Exterior representation of the global flavor permutation.
    X = np.zeros((d, d))
    for col, state in enumerate(zero):
        swapped = tuple(p ^ 1 for p in state)
        inversions = sum(p > q for p, q in combinations(swapped, 2))
        X[loc[tuple(sorted(swapped))], col] = (-1) ** inversions
    _same(X @ X, eye)

    # Two-particle orbital Casimir on ordered tensor factors (up, down).
    jplus = np.diag(ladder, -1)
    I = np.eye(n)
    R = np.kron(jplus, I) + np.kron(I, jplus)
    m = np.arange(n) - (n - 1) / 2
    M = (m[:, None] + m[None, :]).ravel()
    casimir = R.T @ R + np.diag(M * (M + 1))

    eigenvalues, channels = _eigh(casimir)
    js = np.arange(n)
    labels = np.repeat(js, 2 * js + 1)
    _same(eigenvalues, labels * (labels + 1))

    # Pair contraction A_ij = c_{j,d} c_{i,u}.
    # Flatten (ordered orbital pair, spectator) in C order.
    rows, cols, signs = [], [], []
    for col, state in enumerate(zero):
        for p, tail, sp in _remove(state):
            if p % 2:
                continue
            for q, residual, sq in _remove(tail):
                if q % 2:
                    row = (p // 2) * n + q // 2
                    rows.append(row * len(rest) + rest[residual])
                    cols.append(col)
                    signs.append(sp * sq)

    pair = sparse.csr_matrix(
        (signs, (rows, cols)),
        shape=(n * n * len(rest), d), dtype=np.float64
    )
    spectator = sparse.eye(len(rest), dtype=np.float64, format="csr")

    # Contract whole irreducible subspaces, independent of eigenvector
    # choices within each degenerate two-particle Casimir eigenspace.
    for r, strength in enumerate((4.75, 1.0)):
        ell = n - 1 - r
        C = channels[:, labels == ell]
        _require(C.shape[1] == 2 * ell + 1, "Pair multiplicity failed")
        P = C @ C.T
        _same(P @ P, P)
        _same(M[:, None] * P, P * M[None, :])

        # Equal spectators and total M=0 force equal pair weights.
        # Exclude only structurally forbidden entries, without a cutoff.
        orbital = sparse.csr_matrix(
            np.where(M[:, None] == M[None, :], P, 0.0)
        )
        B = sparse.kron(orbital, spectator, format="csr") @ pair
        H += (2 * strength) * (pair.T @ B).toarray()

    for A in (H, L2, X):
        _same(A, A.T)
    for A, B in ((H, L2), (H, X), (L2, X)):
        _same(A @ B, B @ A)

    return dict(keys=keys,H=H,L2=L2,X=X)


import json
from hashlib import sha256
from math import ceil
from pathlib import Path

# The worker must set these before the prefix imports NumPy.
os.environ["OPENBLAS_CORETYPE"] = "Haswell"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from scipy.linalg import eigh, eigvalsh
from scipy.sparse import csr_matrix


_SECTORS = ((0, 1, 3), (0, -1, 2), (2, 1, 2))


def _dimensions(n, keys):
    """Count fixed-M weights in the spin-x single-particle basis."""
    weights = Counter()
    words = []
    for occ in combinations(range(2 * n), n):
        m = sum(p // 2 for p in occ) - n * (n - 1) // 2
        parity = (-1) ** sum(p & 1 for p in occ)
        weights[m, parity] += 1
        if m == 0:
            words.append(sum(1 << p for p in occ))

    _require(keys.dtype == np.uint64 and
             np.array_equal(keys, np.asarray(sorted(words), dtype=np.uint64)),
             "Incomplete or unordered occupation basis")

    dims = []
    for ell, parity, width in _SECTORS:
        dim = weights[ell, parity] - weights[ell + 1, parity]
        _require(dim >= width, "Insufficient sector dimension")
        _require(n < 7 or dim > width, "Unexpected retained-space saturation")
        dims.append(int(dim))
    _require(n != 4 or dims[1] == 2, "Odd scalar dimension mismatch")
    return dims


def _field_and_seeds(n, keys):
    """Evaluate diagonal spin densities on complete occupation words."""
    shifts = 2 * np.arange(n, dtype=np.uint64)
    sites = (keys[:, None] >> shifts) & np.uint64(3)
    spin = np.array([0., 1., -1., 0.])[sites]
    single = np.all(np.abs(spin) == 1, axis=1)
    _require(int(single.sum()) == 2 ** n, "Invalid Slater support")

    F = single.astype(np.float64) * (2. ** (-0.5 * n))
    D = spin.sum(axis=1)
    s = (n - 1) / 2
    m = np.arange(n, dtype=np.float64) - s
    weights = 3 * m * m - s * (s + 1)
    Q = spin @ weights
    u = np.cos(np.arange(1, len(keys) + 1, dtype=np.float64))

    DF = D * F
    scalar = (D * D - n) * F
    tensor = Q * DF
    _same(F @ F, 1.)
    _same(DF @ DF, float(n))
    _same(F @ scalar, 0.)
    _same(scalar @ scalar, float(2 * n * (n - 1)))
    _same(weights.sum(), 0.)
    _same(tensor @ tensor, (n - 2) * (weights @ weights))
    _require(np.all(DF[~single] == 0.) and
             np.all(scalar[~single] == 0.) and
             np.all(tensor[~single] == 0.), "Collective seed support failed")

    # A spin flip exchanges adjacent modes at a singly occupied site.
    # No occupied mode lies strictly between the two modes.
    A = np.zeros((len(keys), len(keys)), dtype=np.float64)
    for i in range(n):
        col = np.flatnonzero(spin[:, i])
        target = keys[col] ^ np.uint64(3 << (2 * i))
        row = np.searchsorted(keys, target)
        _require(np.all(row < len(keys)) and
                 np.array_equal(keys[row], target), "Field leaves M=0")
        A[row, col] = -3.16

    _require(np.array_equal(A, A.T), "Asymmetric field")
    _require(np.array_equal(np.count_nonzero(A, axis=0),
                            np.count_nonzero(spin, axis=1)),
             "Incomplete field support")
    _same(csr_matrix(A) @ F, (-3.16 * n) * F)

    seeds = (np.column_stack((F, scalar, u)),
             np.column_stack((DF, u)),
             np.column_stack((tensor, u)))
    return A, seeds


def _check_block(q, L2, X, ell, parity):
    _require(np.isfinite(q).all(), "Nonfinite trial block")
    residuals = (
        q.T @ q - np.eye(q.shape[1]),
        L2 @ q - ell * (ell + 1) * q,
        X @ q - parity * q,
    )
    for residual in residuals:
        _require(np.linalg.norm(residual) <= 1.e-9,
                 "Orthonormality or symmetry residual failed")


def _coordinates(L2, X, dims):
    """Resolve only symmetry operators, without spectral information from H."""
    joint = L2 + 0.5 * X
    labels, vectors = eigh(joint, subset_by_value=(-1., 7.),
                           overwrite_a=True, driver="evr")
    bases = []
    for (ell, parity, width), dim in zip(_SECTORS, dims):
        target = ell * (ell + 1) + 0.5 * parity
        select = np.abs(labels - target) <= 1.e-9
        _require(int(select.sum()) == dim, "Symmetry multiplicity mismatch")
        U = np.ascontiguousarray(vectors[:, select])
        bases.append(U)
    return bases


def _positive_qr(y):
    _require(np.isfinite(y).all(), "Nonfinite propagation input")
    z, r = np.linalg.qr(y, mode="reduced")
    diagonal = np.diag(r)
    magnitude = np.abs(diagonal)
    _require(magnitude.max() > 0. and
             magnitude.min() >= 1.e-10 * magnitude.max(),
             "Relative QR rank failed")
    signs = np.where(diagonal < 0., -1., 1.)
    z *= signs[None, :]
    r *= signs[:, None]
    _require(np.all(np.diag(r) > 0.), "Nonpositive QR diagonal")
    _same(z @ r, y)
    return z


def _span_rank(history):
    # The symmetry embedding is isometric, so the coordinate matrix has
    # the same nonzero singular values as the full propagated columns.
    singular = np.linalg.svd(np.concatenate(history, axis=1),
                             compute_uv=False)
    _require(np.isfinite(singular).all() and singular[0] > 0.,
             "Invalid cumulative span")
    return int(np.count_nonzero(singular > 1.e-9 * singular[0]))


def _symmetric(a):
    return 0.5 * (a + a.T)


def _trial_roots(q, field, interaction):
    gram = _symmetric(q.T @ q)
    metric = eigvalsh(gram)
    _require(metric[0] > 1.e-10 * metric[-1] and metric[-1] > 0.,
             "Invalid trial metric")
    a = _symmetric(q.T @ (field @ q))
    v = _symmetric(q.T @ (interaction @ q))
    roots = eigvalsh(a + v, gram, type=1)
    _require(len(roots) == q.shape[1] and np.isfinite(roots).all(),
             "Invalid retained-block roots")
    return roots


def _observables(roots):
    even, odd, tensor = roots
    energy = np.array([even[0], odd[0], even[1], tensor[0]],
                      dtype=np.float64)
    gaps = energy[1:] - energy[0]
    _require(np.all(gaps > 0.), "Nonpositive trial gap")
    values = np.concatenate((energy, gaps, 3. * gaps[:2] / gaps[2]))
    _require(values.shape == (9,) and np.isfinite(values).all(),
             "Invalid trial coordinates")
    return values.tolist()


def _trial_sum(n):
    raw = exact(n)
    _require(set(raw) == {"keys", "H", "L2", "X"},
             "Unexpected reference operator payload")
    keys = raw["keys"]
    dims = _dimensions(n, keys)
    for name in ("H", "L2", "X"):
        operator = raw[name]
        _require(operator.shape == (len(keys), len(keys)) and
                 operator.dtype == np.float64 and np.isfinite(operator).all(),
                 "Invalid reference matrix")

    raw["A"], seeds = _field_and_seeds(n, keys)
    bases = _coordinates(raw["L2"], raw["X"], dims)
    H = csr_matrix(raw["H"])
    L2 = csr_matrix(raw["L2"])
    X = csr_matrix(raw["X"])
    field = csr_matrix(raw["A"])
    interaction = H - field

    bound = 9.5 * (n * n // 4) + 6.32 * n + 1.
    steps = [ceil(1.5 * bound), ceil(2.5 * bound)]
    shift = 3.16 * n

    histories = []
    current = []
    for c, (ell, parity, width) in enumerate(_SECTORS):
        U = bases[c]
        _check_block(U, L2, X, ell, parity)
        y = U.T @ seeds[c]
        # The collective seeds already have the prescribed symmetry.
        # The generic cosine seed is projected without further restrictions.
        _same(U @ y[:, :-1], seeds[c][:, :-1])
        z = _positive_qr(y)
        _require(z.shape == (dims[c], width), "Initial width mismatch")
        q = U @ z
        _check_block(q, L2, X, ell, parity)
        histories.append([z])
        current.append(q)

    ranks, spans, values = [], [], []
    previous = 0
    for d, stop in enumerate(steps):
        depth_ranks, depth_spans, roots = [], [], []
        for c, (ell, parity, width) in enumerate(_SECTORS):
            U = bases[c]
            q = current[c]
            for iteration in range(previous, stop):
                wq = q - (H @ q + shift * q) / bound
                z = _positive_qr(U.T @ wq)
                q = U @ z
                _check_block(q, L2, X, ell, parity)
                histories[c].append(z)

            _require(len(histories[c]) == stop + 1,
                     "Propagation depth mismatch")
            singular = np.linalg.svd(q, compute_uv=False)
            rank = int(np.count_nonzero(singular > 1.e-10 * singular[0]))
            span = _span_rank(histories[c])
            _require(rank == width and rank <= span <= dims[c],
                     "Retained rank or span mismatch")

            current[c] = q
            raw[f"q{d}{c}"] = np.ascontiguousarray(q)
            depth_ranks.append(rank)
            depth_spans.append(span)
            roots.append(_trial_roots(q, field, interaction))

        ranks.append(depth_ranks)
        spans.append(depth_spans)
        values.append(_observables(roots))
        previous = stop

    row = dict(n=n, steps=steps, dims=dims, ranks=ranks,
               spans=spans, values=values)
    return raw, row


def run(label, out):
    case = json.loads(Path(__file__).with_name("cases.json").read_bytes())
    _require(isinstance(case, dict) and
             set(case) == {"kind", "sizes"} and case["kind"] == "sum" and
             isinstance(case["sizes"], list) and len(case["sizes"]) == 1,
             "Unexpected deterministic sum case")
    n = case["sizes"][0]
    _require(type(n) is int and 4 <= n <= 8, "Unsupported orbital count")

    raw, row = _trial_sum(n)
    for name, array in raw.items():
        expected = np.uint64 if name == "keys" else np.float64
        _require(array.dtype == expected and np.isfinite(array).all(),
                 "Invalid sealed array")

    archive = out / "raw.npz"
    with archive.open("xb") as fp:
        np.savez_compressed(fp, **raw)
    result = dict(schema="ising/2", case=case, label=label, rows=[row],
                  measurements=sha256(archive.read_bytes()).hexdigest())
    with (out / "result.json").open("x", encoding="utf-8") as fp:
        json.dump(result, fp, sort_keys=True, allow_nan=False,
                  separators=(",", ":"))
