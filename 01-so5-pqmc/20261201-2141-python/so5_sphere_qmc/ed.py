"""Small-sphere, fixed-charge ED reference, independent of the HS decomposition.

Each orbital carries (up,0), (up,1), (down,0), (down,1), in this order.
Energy uses unit density pseudopotential and a normally ordered interaction.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb, sqrt

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import eigsh, expm_multiply


def _sector_basis(n):
    """N electrons per spin and valley, Lz=0. The trial belongs to this sector."""
    up_spins = defaultdict(list)
    for modes in combinations(range(2 * n), n):
        valley_zero = sum(slot % 2 == 0 for slot in modes)
        orbital_sum = sum(slot // 2 for slot in modes)
        bits = sum(1 << (4 * (slot // 2) + slot % 2) for slot in modes)
        up_spins[valley_zero, orbital_sum].append(bits)

    states = []
    for (valley_zero, orbital_sum), up_states in up_spins.items():
        partners = up_spins.get((n - valley_zero, n * (n - 1) - orbital_sum), ())
        states.extend(up | (down << 2) for up in up_states for down in partners)
    return tuple(sorted(states))


def _remove_pair(state, i, j):
    """Apply c_j c_i to occupied modes, including their fermionic signs."""
    without_i = state ^ (1 << i)
    parity = bin(state & ((1 << i) - 1)).count("1")
    parity += bin(without_i & ((1 << j) - 1)).count("1")
    return without_i ^ (1 << j), (-1 if parity % 2 else 1)


@lru_cache(maxsize=5)
def _contact_terms(n):
    if not isinstance(n, int) or isinstance(n, bool) or not 1 <= n <= 5:
        raise ValueError("The ED reference supports integer N=1 through 5.")
    states = _sector_basis(n)
    dim = len(states)
    h_den = csr_matrix((dim, dim))
    h_pair = csr_matrix((dim, dim))
    for orbital_sum in range(2 * n - 1):
        # Highest-spin CG coefficients at fixed M (orbital indices start at 0).
        orbitals = []
        for a in range(max(0, orbital_sum - n + 1), min(n - 1, orbital_sum) + 1):
            b = orbital_sum - a
            coeff = sqrt(comb(n - 1, a) * comb(n - 1, b) / comb(2*n - 2, orbital_sum))
            orbitals.append((a, b, coeff))

        residual_index = {}
        factors = {}
        for f1, f2 in combinations(range(4), 2):
            rows, cols, coeffs = [], [], []
            for a, b, coeff in orbitals:
                i, j = 4*a + f1, 4*b + f2
                occupied = (1 << i) | (1 << j)
                for col, state in enumerate(states):
                    if state & occupied != occupied:
                        continue
                    residual, sign = _remove_pair(state, i, j)
                    row = residual_index.setdefault(residual, len(residual_index))
                    rows.append(row)
                    cols.append(col)
                    coeffs.append(coeff * sign)
            factors[f1, f2] = (rows, cols, coeffs)

        symplectic_pair = csr_matrix((len(residual_index), dim))
        for flavors, (rows, cols, coeffs) in factors.items():
            factor = coo_matrix((coeffs, (rows, cols)), shape=symplectic_pair.shape).tocsr()
            # Both flavor orderings contribute to the normal-ordered density.
            h_den += 2 * (factor.T @ factor)
            if flavors in ((0, 3), (1, 2)):
                symplectic_pair += factor
        h_pair += symplectic_pair.T @ symplectic_pair
    return states, h_den, h_pair


def hamiltonian(n, g):
    """Return the sector basis (bitstrings) and the sparse ED Hamiltonian."""
    if not np.isfinite(g):
        raise ValueError("g must be finite.")
    states, h_den, h_pair = _contact_terms(n)
    return states, h_den - g * h_pair


def exact(n, g, theta, *, angular=False):
    """Midpoint expectations in exp(-theta H/2)|trial>, plus sector ground data."""
    if not np.isfinite(theta) or theta < 0:
        raise ValueError("theta must be finite and nonnegative.")
    states, h = hamiltonian(n, g)
    dim = len(states)
    trial_bits = sum((1 << (4*m)) | (1 << (4*m + 3)) for m in range(n))
    trial = np.zeros(dim)
    trial[states.index(trial_bits)] = 1
    m2_diagonal = np.array([
        ((2 * bin(state & trial_bits).count("1") - 2*n) / n)**2 for state in states
    ])

    if dim <= 512:
        levels, vectors = np.linalg.eigh(h.toarray())
        coefficients = vectors.T @ trial
        state = vectors @ (np.exp(-0.5 * theta * (levels - levels[0])) * coefficients)
    else:
        rng = np.random.default_rng(37075)
        levels, vectors = eigsh(h, k=2, which="SA", tol=1e-12, v0=rng.normal(size=dim))
        order = np.argsort(levels)
        levels, vectors = levels[order], vectors[:, order]
        # The energy shift only changes the normalization of the projected state.
        shifted = h.copy()
        shifted.setdiag(shifted.diagonal() - levels[0])
        state = expm_multiply(-0.5 * theta * shifted, trial)

    norm = np.linalg.norm(state)
    if not np.isfinite(norm) or norm == 0:
        raise FloatingPointError("Projected trial norm vanished.")
    state /= norm
    unique = levels[1] - levels[0] > 1e-9 * max(1.0, abs(levels[0]))
    result = {
        "n": n,
        "g": float(g),
        "theta": float(theta),
        "dimension": dim,
        "energy": float(state @ (h @ state)),
        "m2": float((state**2) @ m2_diagonal),
        "ground_energy": float(levels[0]),
        "ground_m2": float((vectors[:, 0]**2) @ m2_diagonal) if unique else None,
        "trial_ground_overlap_squared": float((vectors[:, 0] @ trial)**2) if unique else None,
        "ground_unique_in_sector": bool(unique),
    }
    if angular:
        from .angular import angular_ed
        s0, s1 = angular_ed(states, state, n)
        result.update(s0=float(s0), s1=float(s1),
                      correlation_ratio=float(1 - s1/s0) if s0 > 0 else None)
    return result
