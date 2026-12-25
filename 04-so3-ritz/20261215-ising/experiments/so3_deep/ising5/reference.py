"""Independent Ising 5 physical operators and full symmetry-resolved ED.

Adapted from ising4/reference.py. Use exterior contractions in ascending
creator order, and two-particle Casimir projectors on ordered up-down pairs.
The first moments A_z, V_z include the physical couplings but no angular CG
conversion or dimensionless energy scale. Off-diagonal angular sectors use
M=0. For equal nonzero angular momentum use M=+1, with phases fixed by L_+.
No solver data or solver imports enter this module.
"""
from collections import Counter
from itertools import combinations
from operator import index

import numpy as np


SECTORS = ((0, 1), (0, -1), (2, 1), (1, -1), (1, 1), (3, 1), (2, -1))
LINKS = ((3, 1), (4, 0), (2, 4), (5, 2), (6, 3))
SAME = (2, 3, 4)
SLOTS = ((0, 0), (1, 0), (0, 1), (2, 0), (3, 0), (4, 0))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check(a, b, message):
    a, b = np.asarray(a), np.asarray(b)
    require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
            and np.allclose(a, b, atol=2e-10, rtol=2e-12), message)


def absolute_residual(h, vec, energy):
    """Largest column 2-norm in unscaled energy units (orthonormal basis)."""
    err = np.linalg.norm(h @ vec - vec*energy, axis=0)
    require(np.isfinite(err).all() and np.max(err) <= 5e-10, "Absolute residual")
    return float(np.max(err))


def eigh(a):
    check(a, a.T, "Hermiticity")
    w, v = np.linalg.eigh((a + a.T)/2)
    check(v.T @ v, np.eye(len(a)), "Orthonormal eigenbasis")
    check(a @ v, v*w, "Eigenproblem")
    require(np.all(np.diff(w) >= 0), "Unsorted eigenvalues")
    return w, v


def remove(state):
    for k, p in enumerate(state):
        yield p, state[:k] + state[k+1:], (-1)**k


def word(state):
    return sum(1 << p for p in state)


def annihilation(n, states, mid):
    from scipy import sparse
    rows, cols, signs = ([[] for _ in range(2*n)] for _ in range(3))
    for col, state in enumerate(states):
        for p, tail, sign in remove(state):
            rows[p].append(mid[tail])
            cols[p].append(col)
            signs[p].append(sign)
    return tuple(sparse.csr_matrix(
        (signs[p], (rows[p], cols[p])),
        shape=(len(mid), len(states)), dtype=np.float64
    ) for p in range(2*n))


def pair_kernel(n, m, ladder):
    # Construct the complete two-spin-s Casimir without using the solver's
    # analytic channel amplitudes. M_pair is diagonal in ordered pair space.
    j = np.diag(ladder, -1)
    raise_pair = np.kron(j, np.eye(n)) + np.kron(np.eye(n), j)
    magnetic = (m[:, None] + m[None, :]).ravel()
    casimir = raise_pair.T @ raise_pair + np.diag(magnetic * (magnetic+1))
    eigenvalues, channels = eigh(casimir)
    js = np.arange(n)
    labels = np.repeat(js, 2*js+1)
    check(eigenvalues, labels*(labels+1), "Two-body Casimir multiplicities")
    kernel = np.zeros_like(casimir)
    for r, strength in enumerate((4.75, 1.)):
        c = channels[:, labels == n-1-r]
        p = c @ c.T
        check(p @ p, p, "Pair projector")
        check(magnetic[:, None]*p, p*magnetic, "Pair magnetic weight")
        kernel += 2*strength*p
    # Zero only entries structurally forbidden by conservation of M_pair.
    return np.where(magnetic[:, None] == magnetic, kernel, 0.), magnetic


def operators(n, states, a, rest, m, interaction, weights):
    from scipy import sparse
    # One-body field and its z moment.
    flips = [a[2*i].T @ a[2*i+1] for i in range(n)]
    flip = sum(flips)
    dipole = sum(m[i]*flips[i] for i in range(n))
    field = -3.16*(flip + flip.T).toarray()
    az = -3.16*(dipole + dipole.T).toarray()

    # Pair map c_{j,down} c_{i,up}: rows (i,j,spectator) in C order.
    rows, cols, signs = [], [], []
    for col, state in enumerate(states):
        for p, tail, sp in remove(state):
            if p % 2:
                continue
            for q, spectator, sq in remove(tail):
                if q % 2:
                    rows.append(((p//2)*n + q//2)*len(rest) + rest[spectator])
                    cols.append(col)
                    signs.append(sp*sq)
    pair = sparse.csr_matrix((signs, (rows, cols)),
                             shape=(n*n*len(rest), len(states)), dtype=float)
    scatter = interaction @ pair
    v = (pair.T @ scatter).toarray()
    vz = (pair.T @ scatter.multiply(weights[:, None])).toarray()
    for z in (az, v, vz):
        check(z, z.T, "Hermitian insertion")
    return field + v, az, vz


def physical(n):
    from scipy import sparse
    modes = range(2*n)
    shells = {0: [], 1: [], -1: []}
    counts = Counter()
    for state in combinations(modes, n):
        magnetic = sum(p//2 for p in state) - n*(n-1)//2
        # Count the same weights in the exchange-diagonal x-spin basis.
        counts[magnetic, (-1)**sum(p % 2 for p in state)] += 1
        if magnetic in shells:
            shells[magnetic].append(state)
    for shell in shells.values():
        shell.sort(key=word)
    zero, one = shells[0], shells[1]
    loc = {state: i for i, state in enumerate(zero)}
    mid = {state: i for i, state in enumerate(combinations(modes, n-1))}
    rest = {state: i for i, state in enumerate(combinations(modes, n-2))}
    a, b, c = (annihilation(n, shells[q], mid) for q in (0, 1, -1))
    m = np.arange(n) - (n-1)/2
    steps = np.arange(1, n)
    ladder = np.sqrt(steps*(n-steps))
    kernel, pair_m = pair_kernel(n, m, ladder)
    interaction = sparse.kron(sparse.csr_matrix(kernel),
                              sparse.eye(len(rest), format="csr"), format="csr")
    weights = np.repeat(pair_m/2, len(rest))
    h, az, vz = operators(n, zero, a, rest, m, interaction, weights)
    h1, az1, vz1 = operators(n, one, b, rest, m, interaction, weights)

    # L+ connects M=0 to M=+1. The D and Q ladders independently connect
    # M=0 to M=±1 for the two additional spin-two trial columns.
    plus = [b[p+2].T @ a[p] for p in range(2*n-2)]
    minus = [c[p].T @ a[p+2] for p in range(2*n-2)]
    raise_m = sum(ladder[p//2]*op for p, op in enumerate(plus)).tocsr()
    l2 = (raise_m.T @ raise_m).toarray()
    check(raise_m @ h, h1 @ raise_m, "H and L+")
    model = dict(H=h, L2=l2, R=raise_m, A=az, V=vz, A1=az1, V1=vz1,
                 keys=np.array(list(map(word, zero)), dtype=np.uint64),
                 keys1=np.array(list(map(word, one)), dtype=np.uint64))
    for label, steps in (("p", plus), ("m", minus)):
        spin = [(-1)**p*ladder[p//2]*op for p, op in enumerate(steps)]
        model["D"+label] = sum(spin).tocsr()
        model["Q"+label] = sum((m[p//2]+m[p//2+1])*op
                                for p, op in enumerate(spin)).tocsr()

    # Exterior representation of the global flavor permutation.
    x = np.zeros_like(h)
    for col, state in enumerate(zero):
        swapped = tuple(p ^ 1 for p in state)
        inversions = sum(p > q for p, q in combinations(swapped, 2))
        x[loc[tuple(sorted(swapped))], col] = (-1)**inversions
    check(x @ x, np.eye(len(zero)), "X involution")
    for op in (h, l2, az, vz):
        check(op, op.T, "Hermitian operator")
        check(op @ x, x @ op, "Exchange symmetry")
    check(h @ l2, l2 @ h, "Rotational invariance")
    model["X"] = x
    return model, counts


def exact(n):
    """Return physical operators separately from ED data for independent S."""
    n = index(n)
    require(n in range(4, 9), "Supported orbital counts are 4 through 8")
    model, counts = physical(n)
    h, l2, x = model["H"], model["L2"], model["X"]
    joint, basis = eigh(l2 + 0.5*x)
    states, ed = {}, {"ed_abs_resid": 0.}
    covered = 0
    for ell in range(max(m for m, _ in counts)+1):
        angular = ell*(ell+1)
        for parity in (-1, 1):
            rank = counts[ell, parity] - counts[ell+1, parity]
            mask = np.abs(joint - (angular + 0.5*parity)) < 1e-9
            require(rank >= 0 and int(mask.sum()) == rank, "Joint multiplicity")
            if not rank:
                continue
            q = basis[:, mask]
            energies, vectors = eigh(q.T @ h @ q)
            psi = q @ vectors
            ed["ed_abs_resid"] = max(ed["ed_abs_resid"], absolute_residual(h, psi, energies))
            check(h @ psi, psi*energies, "Full ED residual")
            check(l2 @ psi, angular*psi, "ED angular label")
            check(x @ psi, parity*psi, "ED exchange parity")
            covered += rank
            if (ell, parity) in SECTORS:
                i = SECTORS.index((ell, parity))
                states[i] = psi
                ed[f"E{i}"] = energies
    require(covered == len(h) and len(states) == len(SECTORS), "Incomplete ED")
    ed["energy"] = np.array([ed[f"E{i}"][p] for i, p in SLOTS])
    raised = {}
    for i, (ell, _) in enumerate(SECTORS):
        if ell:
            raised[i] = (model["R"] @ states[i])/np.sqrt(ell*(ell+1))
            check(raised[i].T @ raised[i], np.eye(raised[i].shape[1]), "M=1 norm")

    for name in ("A", "V"):
        z, z1 = model[name], model[name+"1"]
        for i, j in LINKS:
            t = states[i].T @ z @ states[j]
            ed[f"{name}{i}{j}"] = t
            # CG(M=1)/CG(M=0) for output ell and input ell-1.
            ell = SECTORS[i][0]
            if ell > 1:
                check(raised[i].T @ z1 @ raised[j],
                      np.sqrt(1.-1./ell**2)*t, "Adjacent angular CG")
        for i in SAME:
            t = raised[i].T @ z1 @ raised[i]
            check(t, t.T, "M=1 moment")
            ed[f"{name}{i}{i}"] = t
        # The q=0 moment of an M=0 state has no same-ell contribution.
        # For every source used in Q_K, both adjacent targets are complete.
        for i in range(5):
            ell, parity = SECTORS[i]
            image = z @ states[i]
            target = np.hstack([states[j] for j, (l, xj) in enumerate(SECTORS)
                                if xj == parity and abs(l-ell) == 1])
            check(target @ (target.T @ image), image, "Angular selection rule")
    return model, ed
