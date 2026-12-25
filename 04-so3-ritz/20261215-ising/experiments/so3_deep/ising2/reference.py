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

    # Joint symmetry labels are separated by at least one unit.
    # Weight-space differences independently determine multiplicities.
    joint, basis = _eigh(L2 + 0.5 * X)
    spectra = {}

    for ell in range(max(m for m, parity in counts) + 1):
        angular = ell * (ell + 1)
        for parity in (-1, 1):
            rank = counts[ell, parity] - counts[ell + 1, parity]
            mask = np.abs(joint - (angular + 0.5 * parity)) < 1e-9
            _require(rank >= 0 and int(mask.sum()) == rank,
                     "Joint sector multiplicity failed")
            if not rank:
                continue

            Q = basis[:, mask]
            _same(Q.T @ Q, np.eye(rank))
            _same(L2 @ Q, angular * Q)
            _same(X @ Q, parity * Q)

            energies, vectors = _eigh(Q.T @ H @ Q)
            psi = Q @ vectors
            _same(H @ psi, psi * energies)
            _same(L2 @ psi, angular * psi)
            _same(X @ psi, parity * psi)
            spectra[ell, parity] = energies

    _require(sum(map(len, spectra.values())) == d,
             "Incomplete symmetry decomposition")
    for sector, required in (((0, 1), 2), ((0, -1), 1), ((2, 1), 1)):
        _require(len(spectra.get(sector, ())) >= required,
                 "Required sector multiplicity missing")

    # Preserve multiplicities when selecting the two even scalar roots.
    energy = np.array([
        spectra[0, 1][0],
        spectra[0, -1][0],
        spectra[0, 1][1],
        spectra[2, 1][0],
    ], dtype=np.float64)
    _require(energy.shape == (4,) and np.isfinite(energy).all(),
             "Invalid selected energies")

    return dict(keys=keys, H=H, L2=L2, X=X, energy=energy)

def run(label,out):
    import json
    from hashlib import sha256
    from pathlib import Path
    case=json.loads(Path(__file__).with_name("cases.json").read_bytes())
    _require(any(case==dict(kind="reference",sizes=[n]) for n in range(4,9)),"Unexpected reference case")
    raw={}
    for n in case["sizes"]:
        raw.update(exact(n))
    with (out/"raw.npz").open("xb") as fp:
        np.savez_compressed(fp,**raw)
    result=dict(schema="ising/2",case=case,label=label,rows=[],
                measurements=sha256((out/"raw.npz").read_bytes()).hexdigest())
    with (out/"result.json").open("x") as fp:
        json.dump(result,fp,allow_nan=False,sort_keys=True,separators=(",",":"))
