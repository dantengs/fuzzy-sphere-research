"""Independent capped-pole validator for 3 <= n <= 6.

Stage alongside neutral.py and charges.py.

Pole coordinates use flavor-major CAR ordering. The independent neutral
reference uses orbital-major CAR ordering. No Hamiltonian eigenvectors,
solver inputs, stored numerical results, or rotation kernels are used.
"""

from itertools import combinations
from math import comb

import numpy as np
from scipy.sparse import csr_matrix, eye

from charges import incidence, states, _sp4
from neutral import Shell


__all__ = ["calculate"]

_REAL = np.longdouble
_CUTOFF = _REAL("1e-9")
_DEPTH = 8

# Internal consistency checks, independent of the deflation threshold.
_ATOL = 3.0e-10
_RTOL = 3.0e-10


def _check(x, y, label):
    a = np.asarray(x)
    b = np.asarray(y)
    if a.shape != b.shape:
        raise ArithmeticError(label + " shape")
    if not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)):
        raise ArithmeticError(label + " nonfinite")
    if not np.allclose(a, b, atol=_ATOL, rtol=_RTOL):
        raise ArithmeticError(label)


def _zero(x, label):
    _check(x, np.zeros_like(x), label)


def _current_sector(n, neutral):
    """Complete positive-charge basis and R+ from the neutral basis.

    Every positive-charge determinant admits at least one lowering
    transition because its Z charge is +2.
    """
    targets = []
    sources = []
    signs = []
    weighted = []

    for i in range(n):
        m = i - (n - 1) / 2.0
        for f in (0, 1):
            lo = 4 * i + f
            hi = lo + 2
            mask = (1 << lo) | (1 << hi)
            col = np.flatnonzero((neutral & mask) == (1 << hi))
            x = neutral[col]
            sign = 1 - 2 * ((x >> (lo + 1)) & 1)

            targets.append(x ^ mask)
            sources.append(col)
            signs.append(sign.astype(float))
            weighted.append(m * sign)

    positive, row = np.unique(
        np.concatenate(targets), return_inverse=True
    )
    row = row.ravel()
    col = np.concatenate(sources)
    shape = (len(positive), len(neutral))

    rp = csr_matrix(
        (np.concatenate(signs), (row, col)), shape=shape
    )
    jp = csr_matrix(
        (np.concatenate(weighted), (row, col)), shape=shape
    )

    counts = [
        sum((positive >> (4 * i + f)) & 1 for i in range(n))
        for f in range(4)
    ]
    if not np.all(counts[0] - counts[3] == 1):
        raise ArithmeticError("first positive charge")
    if not np.all(counts[1] - counts[2] == 1):
        raise ArithmeticError("second positive charge")

    return positive, rp, jp


def _raw_operators(n, orbital):
    """Build full H-U and C2 in flavor-major determinant coordinates.

    The sparse bridge sends flavor-major amplitudes to orbital-major
    amplitudes and includes the CAR permutation sign.
    """
    size = len(orbital)
    occ = (
        orbital[None, :]
        >> np.arange(4 * n, dtype=np.int64)[:, None]
    ) & 1

    sites = [4 * i + f for f in range(4) for i in range(n)]
    words = np.zeros(size, dtype=np.int64)
    phase = np.ones(size, dtype=np.int64)

    for k, old in enumerate(sites):
        words |= occ[old] << k
        crossings = sum(
            occ[j] for j in sites[:k] if j > old
        )
        phase *= 1 - 2 * (occ[old] & crossings)

    order = np.argsort(words)
    basis = words[order]
    if np.any(np.diff(basis) <= 0):
        raise ArithmeticError("flavor-major basis")

    bridge = csr_matrix(
        (
            phase[order].astype(float),
            (order, np.arange(size)),
        ),
        shape=(size, size),
    )

    bits = occ[sites][:, order]
    prefix = np.ones(bits.shape, dtype=np.int8)
    prefix[1:] = np.cumprod(
        1 - 2 * bits[:-1], axis=0, dtype=np.int8
    )

    h = bits[n:3 * n].sum(axis=0)
    holes = 2 * n - bits[:n].sum(axis=0) - bits[3 * n:].sum(axis=0)
    if not np.array_equal(h, holes):
        raise ArithmeticError("particle-hole excitation count")

    # H = 2 sum A_ab^dagger A_ab - P^dagger P.
    # At fixed total orbital M, the residual determinant determines
    # the removed pair's orbital sum. All t may share one incidence map.
    rules = {}
    d_op = -(2 * n - 1) * eye(size, format="csr", dtype=_REAL)

    for a, b in combinations(range(4), 2):
        terms = []
        for i in range(n):
            for j in range(n):
                weight = np.sqrt(
                    _REAL(comb(n - 1, i) * comb(n - 1, j))
                    / _REAL(comb(2 * n - 2, i + j))
                )
                terms.append((a * n + i, b * n + j, weight))

        rules[a, b] = terms
        op = incidence(basis, prefix, terms, True).astype(_REAL)
        d_op = d_op + 2 * (op.T @ op)

    pair = incidence(
        basis, prefix, rules[0, 3] + rules[1, 2], True
    ).astype(_REAL)
    d_op = (d_op - pair.T @ pair).tocsr()
    d_op.eliminate_zeros()

    # All ten generators, including Cartans in charged coordinates.
    # Keep distinct intermediate determinants with all possible charges.
    casimir = csr_matrix((size, size), dtype=float)
    for generator in _sp4():
        # The supplied generators are signed Pauli products / sqrt(8).
        integer = np.rint(np.sqrt(8.0) * generator)
        _check(integer / np.sqrt(8.0), generator, "generator scale")

        terms = [
            (int(a) * n + i, int(b) * n + i, float(integer[b, a]))
            for b, a in zip(*np.nonzero(integer))
            for i in range(n)
        ]
        op = incidence(basis, prefix, terms, False).astype(float)
        casimir = casimir + op.T @ op

    casimir = (casimir * 0.125).tocsr()
    casimir.eliminate_zeros()

    return bridge, d_op, casimir, h


def _project(n, casimir, target, x):
    """Orthogonal Casimir projector on the complete fixed-weight space.

    Integer highest weights arise at even particle number. Each orbital
    contributes at most one unit to a+b, giving a+b <= n.

    Evaluate the projector twice in opposite root orders. In exact
    arithmetic this is P^2 = P. The second pass suppresses residual
    components amplified by the first polynomial evaluation.
    """
    spectrum = {
        (a * (a + 3) + b * (b + 1)) // 2
        for a in range(n + 1)
        for b in range(min(a, n - a) + 1)
    }
    if target not in spectrum:
        raise ArithmeticError("Casimir target")

    roots = sorted(spectrum - {target})
    c = casimir.astype(_REAL, copy=False)
    original = np.asarray(x, dtype=_REAL)
    y = original.copy()

    for value in roots[::-1] + roots:
        y += (c @ y - target * y) / _REAL(target - value)

    _check(c @ y, target * y, "Casimir eigenvalue")
    _check(original.T @ y, y.T @ y, "orthogonal projector")

    return y


def _toggle(word, sites):
    """Sequential CAR signs on an orbital-major determinant."""
    sign = 1
    for site in sites:
        bit = 1 << int(site)
        if bin(word & (bit - 1)).count("1") & 1:
            sign = -sign
        word ^= bit
    return word, sign


def _transfers(n, basis, filled):
    """Literal X_Vr F and X_KT F in ordinary determinant amplitudes.

    Construct the pair projectors from the two-orbital L^2 polynomial.
    The ordered pair basis contains both exchange parities.
    """
    m = n - 1
    rs = list(range(0, n, 2))
    index = {int(word): k for k, word in enumerate(basis)}
    x = np.zeros((len(basis), len(rs)), dtype=_REAL)
    stress = np.zeros(len(basis), dtype=_REAL)

    for t in range(2 * m + 1):
        ii = np.arange(max(0, t - m), min(m, t) + 1)
        jj = t - ii
        magnetic = t - m
        size = len(ii)

        diag = (
            magnetic * (magnetic + 1)
            + (m - ii) * (ii + 1)
            + (m - jj) * (jj + 1)
        )
        off = np.sqrt(
            ((m - ii) * (ii + 1) * jj * (m - jj + 1))[:-1]
            .astype(_REAL)
        )
        l2 = (
            np.diag(diag.astype(_REAL))
            + np.diag(off, 1)
            + np.diag(off, -1)
        )

        q = (
            _REAL(3 * magnetic * magnetic) / _REAL(n * m)
            - 1
        )

        for col, r in enumerate(rs):
            ell = m - r
            if abs(magnetic) > ell:
                continue

            target = ell * (ell + 1)
            p = np.eye(size, dtype=_REAL)

            for other in range(abs(magnetic), m + 1):
                if other == ell:
                    continue
                root = other * (other + 1)
                p = (l2 @ p - root * p) / _REAL(target - root)

            _check(p @ p, p, "pair idempotence")
            _check(p.T, p, "pair symmetry")
            _check(p[::-1], p, "even pair exchange")
            _check(np.trace(p), _REAL(1), "pair rank")
            _check(l2 @ p, target * p, "pair angular momentum")

            if r == 0:
                contact = np.array([
                    np.sqrt(
                        _REAL(comb(m, int(i)) * comb(m, int(j)))
                        / _REAL(comb(2 * m, t))
                    )
                    for i, j in zip(ii, jj)
                ])
                _check(p, np.outer(contact, contact), "contact kernel")

            for row, (i, j) in enumerate(zip(ii, jj)):
                for kcol, (k, l) in enumerate(zip(ii, jj)):
                    # Rightmost operation acts first.
                    # c^dag_i1 c^dag_j2 c_l3 c_k0 F.
                    word, sign = _toggle(
                        filled,
                        (4 * k, 4 * l + 3, 4 * j + 2, 4 * i + 1),
                    )
                    pos = index[word]
                    value = sign * p[row, kcol]
                    x[pos, col] += value
                    if r == 0:
                        stress[pos] += q * value

    ranks = np.array([2 * (m - r) + 1 for r in rs], dtype=_REAL)
    _check(x.T @ x, np.diag(ranks), "absolute transfer norms")

    return rs, x, stress


def _chains(seed, d_op, keep, metric):
    """Separate two-pass modified Gram-Schmidt chains at the pole."""
    count = seed.shape[1]
    width = _DEPTH * count
    columns = np.zeros((seed.shape[0], width), dtype=_REAL)
    lengths = np.zeros(width, dtype=_REAL)

    _zero(seed[~keep], "initial pole support")
    capped = d_op[keep][:, keep].tocsr()

    for branch in range(count):
        v = seed[keep, branch].copy()
        accepted = []

        for depth in range(_DEPTH):
            column = depth * count + branch

            if depth:
                v = capped @ accepted[-1]
                for _ in range(2):
                    for old in accepted:
                        v -= (metric * (old @ v)) * old

            length = np.sqrt(metric * (v @ v))
            if not np.isfinite(length):
                raise ArithmeticError("nonfinite pole length")

            lengths[column] = length

            # The measured rejected norm remains in lengths. All later
            # lengths and columns retain their initialized zero values.
            if length <= _CUTOFF:
                break

            v = v / length
            accepted.append(v.copy())
            columns[keep, column] = v

        if accepted:
            frame = np.column_stack(accepted)
            _check(
                metric * (frame.T @ frame),
                np.eye(len(accepted)),
                "pole orthonormality",
            )

    # Independent recurrence check using the complete D image followed
    # by a coordinate mask and a single simultaneous orthogonal projection.
    image = d_op @ columns
    _zero(image[~keep, :count], "first insertion support")

    for branch in range(count):
        for depth in range(_DEPTH):
            col = depth * count + branch

            if depth == 0:
                residual = seed[:, branch].copy()
            else:
                residual = image[:, col - count].copy()
                residual[~keep] = 0
                previous = columns[:, branch:col:count]
                residual -= previous @ (
                    metric * (previous.T @ residual)
                )

            measured = np.sqrt(metric * (residual @ residual))
            _check(measured, lengths[col], "pole residual length")

            if lengths[col] > _CUTOFF:
                _check(
                    residual,
                    lengths[col] * columns[:, col],
                    "pole residual direction",
                )
            else:
                _zero(columns[:, col], "deflated column")

    return columns, lengths, image


def _moments(x, dx):
    return x.T @ x, x.T @ dx, dx.T @ dx


def calculate(n, sector):
    """Return depth-major lengths and physical projected G, B, K."""
    if type(n) is not int or not 3 <= n <= 6:
        raise ValueError("n must be an integer from 3 through 6")
    if sector not in ("S", "J", "T"):
        raise ValueError("sector must be S, J, or T")

    u = 2 * n - 1
    shell = Shell(n)
    neutral = shell.states

    if not np.array_equal(states(n), neutral):
        raise ArithmeticError("independent neutral enumeration")

    filled = sum(9 << (4 * i) for i in range(n))
    f = np.zeros(len(neutral))
    fpos = int(np.searchsorted(neutral, filled))
    if fpos >= len(neutral) or int(neutral[fpos]) != filled:
        raise ArithmeticError("filled determinant")
    f[fpos] = 1.0

    # Independent neutral Casimir via positive-root actions. The
    # supplied neutral basis has zero Cartan charges.
    c_neutral = sum(op.T @ op for op in shell.spin).tocsr()
    a = shell.a

    _check(
        _project(n, c_neutral, 0, f[:, None])[:, 0],
        a,
        "absolute singlet shell",
    )
    _check(a @ a, f @ a, "singlet normalization")

    if sector == "J":
        orbital, rp, jp = _current_sector(n, neutral)
        lower = rp.T.tocsr()
        initial = (jp @ f)[:, None]

        # Literal positive-charge seed, using only the 3 -> 1 term.
        direct = np.zeros(len(orbital))
        for i in range(n):
            word, sign = _toggle(filled, (4 * i + 3, 4 * i + 1))
            pos = int(np.searchsorted(orbital, word))
            if pos >= len(orbital) or int(orbital[pos]) != word:
                raise ArithmeticError("charged seed determinant")
            direct[pos] += sign * (i - (n - 1) / 2.0)

        _check(initial[:, 0], direct, "positive current seed")
        _check(
            direct @ direct,
            sum((i - (n - 1) / 2.0) ** 2 for i in range(n)),
            "positive current norm",
        )

        metric = _REAL(2)
        cap = 3
        target = 3
        ell = 1
        factor = _REAL(-2) / 5
        gram_factor = _REAL(8) / 25
        anchor = (a * shell.current)[:, None]

    else:
        orbital = neutral
        lower = eye(len(neutral), format="csr")
        rs, transfers, stress = _transfers(n, neutral, filled)

        _check(shell.h(f) - u * f, -transfers[:, 0], "DF identity")
        _check(
            shell.potential(f) - u * f,
            transfers[:, 0],
            "contact transfer",
        )
        _check(shell.stress(f), stress, "absolute stress seed")

        projected = _project(n, c_neutral, 0, transfers)
        _check(projected.sum(axis=1), n * a, "scalar closure")
        _check(
            projected[:, 0],
            u * a - shell.h(a),
            "projected contact identity",
        )

        metric = _REAL(1)
        cap = 4
        target = 0
        factor = _REAL(1)
        gram_factor = _REAL(1)

        if sector == "S":
            ell = 0
            d = n * (n + 1) // 2
            seeds = [f]
            anchors = [a]

            # Exclude the final allowed even r. No extra F subtraction.
            for j, r in enumerate(rs[1:-1], start=1):
                dr = 2 * (n - 1 - r) + 1
                coefficient = _REAL(dr) / _REAL(d - u)
                seeds.append(
                    transfers[:, j] + coefficient * transfers[:, 0]
                )
                anchors.append(
                    projected[:, j] + coefficient * projected[:, 0]
                )

            initial = np.column_stack(seeds)
            anchor = np.column_stack(anchors)

        else:
            ell = 2
            initial = stress[:, None]
            anchor = shell.stress(a)[:, None]

    bridge, d_op, c_raw, excitation = _raw_operators(n, orbital)
    keep = excitation <= cap

    seed = bridge.T @ np.asarray(initial, dtype=_REAL)
    _check(bridge @ seed, initial, "CAR coordinate bridge")

    # Cross-check the cap using orbital-major hole occupations.
    orbital_holes = 2 * n - sum(
        (orbital >> (4 * i + ftype)) & 1
        for i in range(n) for ftype in (0, 3)
    )
    mapped_h = np.asarray(abs(bridge) @ excitation).ravel()
    _check(mapped_h, orbital_holes, "independent excitation count")

    pole, lengths, dpole = _chains(seed, d_op, keep, metric)

    def neutralize(x):
        return lower @ (bridge @ x)

    # R- intertwines the charged and neutral H actions. It is injective
    # on the positive-charge space, since the Z eigenvalue is positive.
    unprojected = neutralize(pole)
    full_image = neutralize(dpole)

    _check(
        full_image,
        shell.h(unprojected) - u * unprojected,
        "uncapped unprojected Hamiltonian",
    )

    for vector in (unprojected, full_image):
        _check(
            shell.squared(shell.angular, vector),
            ell * (ell + 1) * vector,
            "unprojected orbital angular momentum",
        )

    # Complete Casimir projection in raw coordinates, before lowering.
    raw_projected = _project(n, c_raw, target, pole)
    raw_d = d_op @ raw_projected
    _check(
        raw_d,
        _project(n, c_raw, target, dpole),
        "Hamiltonian-Casimir commutation",
    )

    # Independent neutral route, lowering before projection.
    neutral_projected = _project(
        n, c_neutral, target, unprojected
    )
    _check(
        neutralize(raw_projected),
        neutral_projected,
        "Casimir lowering intertwiner",
    )

    psi = factor * neutral_projected
    dpsi = shell.h(psi) - u * psi

    _check(
        dpsi,
        factor * neutralize(raw_d),
        "independent projected Hamiltonian",
    )

    count = initial.shape[1]
    _check(
        psi[:, :count] * lengths[None, :count],
        anchor,
        "absolute projected seed normalization",
    )

    if sector == "J":
        # The projected positive root is the upper member of the
        # adjoint root triplet. R+ R- acts on it with eigenvalue two.
        charged = bridge @ raw_projected
        _check(
            rp @ (lower @ charged),
            2 * charged,
            "adjoint ladder normalization",
        )

    # Raw PH is checked only after restoring the internal representation.
    for vector in (psi, dpsi):
        for error, label in zip(
            shell.differences(vector, sector),
            ("orbital L2", "internal C2", "raw PH"),
        ):
            _zero(error, label)

    g, b, k = _moments(psi, dpsi)

    # Independent charge-space contractions, including all off-diagonals.
    rg, rb, rk = _moments(raw_projected, raw_d)
    for actual, other, name in (
        (g, rg, "G"),
        (b, rb, "B"),
        (k, rk, "K"),
    ):
        _check(actual, gram_factor * other, name + " charge conversion")
        _check(actual, actual.T, name + " Hermiticity")

    # Literal unrestricted H and D^2 insertions.
    hpsi = shell.h(psi)
    ddpsi = shell.h(dpsi) - u * dpsi
    _check(psi.T @ hpsi, b + u * g, "absolute H moments")
    _check(psi.T @ ddpsi, k, "unrestricted second moments")
    _check(
        hpsi.T @ hpsi,
        k + u * (b + b.T) + u * u * g,
        "absolute H squared moments",
    )

    # The combined Gram matrix can be singular. A small diagonal shift
    # is used only for this numerical PSD check, never in the output.
    joint = np.asarray(np.block([[g, b], [b.T, k]]), dtype=float)
    scale = max(1.0, float(np.max(np.abs(joint))))
    try:
        np.linalg.cholesky(
            (joint + joint.T) * 0.5
            + _ATOL * scale * np.eye(len(joint))
        )
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError("combined Gram positivity") from exc

    width = _DEPTH * count
    for matrix in (g, b, k):
        if matrix.shape != (width, width):
            raise ArithmeticError("depth-major matrix dimensions")

    def as_list(array):
        value = np.asarray(array, dtype=np.float64)
        if not np.all(np.isfinite(value)):
            raise ArithmeticError("nonfinite JSON output")
        return value.tolist()

    return {
        "n": n,
        "sector": sector,
        "lengths": as_list(lengths),
        "G": as_list(g),
        "B": as_list(b),
        "K": as_list(k),
    }
