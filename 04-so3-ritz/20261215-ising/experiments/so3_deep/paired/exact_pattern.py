"""exact_pattern.py — independent, deterministic common-pattern validator.

Stage alongside explicit.py, charges.py and neutral.py.

Only the complete small-shell determinant spaces are used. No production
rotation kernels, Monte Carlo inputs, stored results or Ritz solves.

The J output combines both raw charge branches. Its projected contractions
use the positive-charge representation with the factor 8/25.

Long-double precision and sparse arithmetic depend on the local platform.
The independent neutral reference includes binary64 incidence coefficients.
"""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb, isqrt

import numpy as np

import explicit as ex
from charges import incidence, states
from neutral import Shell


__all__ = ["calculate"]

_REAL = np.longdouble
_CHECK = ex._check
_ZERO = ex._zero


def _finite(x, label):
    if not np.all(np.isfinite(x)):
        raise ArithmeticError(label + " nonfinite")


def _psd(g, label):
    """Numerical PSD check allowing zero and rank-deficient Gram blocks."""
    _finite(g, label)
    _CHECK(g, g.T, label + " symmetry")

    scale = max(_REAL(1), np.max(np.abs(g)))
    test = np.asarray((g + g.T) / (2 * scale), dtype=np.float64)

    # This shift is confined to the check. Returned matrices are untouched.
    try:
        np.linalg.cholesky(test + ex._ATOL * np.eye(len(g)))
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError(label + " positivity") from exc


def _quadrature(n):
    """Positive-t nodes with exact integer arithmetic before division."""
    m = n - 1
    u = 2 * n - 1
    r = n * m
    k = isqrt(r // 3)
    den = 3 * (2 * k + 1)

    numerators = (
        (m + k, 3 * (k + 1) ** 2 - r),
        (m + k + 1, r - 3 * k ** 2),
    )

    weights = np.zeros(u, dtype=_REAL)

    for t, numerator in numerators:
        if numerator < 0:
            raise ArithmeticError("negative angular weight")
        if numerator == 0:
            continue
        if not 0 <= t < u or t <= m:
            raise ArithmeticError("angular node")
        weights[t] = _REAL(u * numerator) / _REAL(den)

    _finite(weights, "angular weights")
    if not np.any(weights > 0):
        raise ArithmeticError("empty angular quadrature")

    # Check both polynomial moments against the complete discrete sum.
    magnetic = np.arange(u, dtype=np.int64) - m
    _CHECK(weights.sum(), _REAL(u), "quadrature constant")
    _CHECK(
        weights @ (magnetic ** 2).astype(_REAL),
        _REAL(np.sum(magnetic ** 2)),
        "quadrature second moment",
    )
    return weights


def _occupations(n, basis):
    """Orbital-major determinant bits, pattern codes and excitation count."""
    bits = (
        (basis[None, :] >> np.arange(4 * n, dtype=np.int64)[:, None])
        & 1
    ).astype(np.int8)

    occup = bits.reshape(n, 4, len(basis)).sum(axis=1, dtype=np.int64)

    if np.any(occup.sum(axis=0) != 2 * n):
        raise ArithmeticError("particle number")
    if np.any(np.arange(n, dtype=np.int64) @ occup != n * (n - 1)):
        raise ArithmeticError("orbital magnetic quantum number")
    if np.any((occup < 0) | (occup > 4)):
        raise ArithmeticError("occupation digit")

    powers = np.array([5 ** i for i in range(n)], dtype=np.int64)
    codes = powers @ occup
    h = bits[1::4].sum(axis=0) + bits[2::4].sum(axis=0)

    # Check the digit convention independently by decoding the integer.
    for i, power in enumerate(powers):
        if not np.array_equal((codes // power) % 5, occup[i]):
            raise ArithmeticError("base-five occupation encoding")

    excess = np.maximum(occup - 2, 0).sum(axis=0)
    if np.any(excess == 1) or np.any(excess > h):
        raise ArithmeticError("occupation support")

    return bits, codes, h


def _combinatorial_counts(n, current):
    """Independent cap enumeration using particles and holes.

    For each branch the two particle flavors have multiplicities a,b.
    The corresponding hole multiplicities are the same. Equal particle
    and hole orbital sums enforce M=0. Repeated occupation labels retain
    their determinant multiplicity.
    """
    power = [5 ** i for i in range(n)]
    filled_code = 2 * sum(power)
    result = Counter()

    if current:
        # Explicitly include both signs of the charge.
        branches = [(0, 1), (1, 0), (1, 2), (2, 1)]
    else:
        branches = [(0, 0), (1, 1), (2, 2)]

    for a, b in branches:
        groups = defaultdict(list)

        for first in combinations(range(n), a):
            for second in combinations(range(n), b):
                sites = first + second
                groups[sum(sites)].append(sum(power[i] for i in sites))

        for group in groups.values():
            result.update(
                filled_code + particle - hole
                for particle in group
                for hole in group
            )

    return result


def _star(n, bits, basis, weights, x):
    """D_star on the complete orbital-major determinant space.

    Construct each selected pair-sum incidence independently. The two
    singlet terms share residual determinant rows before taking A.T @ A.
    No excitation or occupation-pattern mask is applied here.
    """
    prefix = np.ones(bits.shape, dtype=np.int8)
    prefix[1:] = np.cumprod(
        1 - 2 * bits[:-1], axis=0, dtype=np.int8
    )

    x = np.asarray(x, dtype=_REAL)
    out = -_REAL(2 * n - 1) * x
    m = n - 1

    def add_square(terms, coefficient):
        # A channel can be structurally empty in a fixed-weight space.
        active = [
            (p, q, value)
            for p, q, value in terms
            if np.any(bits[p] & bits[q])
        ]
        if not active:
            return

        op = incidence(basis, prefix, active, True).astype(_REAL)
        out[:] += coefficient * (op.T @ (op @ x))

    for node in np.flatnonzero(weights):
        t = int(node)
        weight = weights[t]
        orbital_pairs = []

        for i in range(max(0, t - m), min(m, t) + 1):
            j = t - i
            coefficient = np.sqrt(
                _REAL(comb(m, i) * comb(m, j))
                / _REAL(comb(2 * m, t))
            )
            orbital_pairs.append((i, j, coefficient))

        _CHECK(
            sum(value * value for _, _, value in orbital_pairs),
            _REAL(1),
            "contact pair normalization",
        )

        rules = {}
        for a, b in combinations(range(4), 2):
            terms = [
                (4 * i + a, 4 * j + b, value)
                for i, j, value in orbital_pairs
            ]
            rules[a, b] = terms
            add_square(terms, 2 * weight)

        add_square(rules[0, 3] + rules[1, 2], -weight)

    _finite(out, "complete weighted insertion")
    return out


def _neutral_star(shell, weights, x):
    """Alternative D_star using the five positive neutral pair channels."""
    n = shell.n
    m = n - 1
    out = -_REAL(2 * n - 1) * x

    for op, coordinate in zip(shell.energy, shell.weights):
        magnetic = np.rint(m * coordinate).astype(np.int64)
        _CHECK(
            m * coordinate,
            magnetic,
            "neutral incidence pair coordinate",
        )
        t = magnetic + m
        if np.any((t < 0) | (t >= len(weights))):
            raise ArithmeticError("neutral incidence pair sum")

        removed = op @ x
        out += op.T @ (weights[t, None] * removed)

    _finite(out, "neutral weighted insertion")
    return out


def calculate(n, key):
    """Return exact pattern contributions for S or J at 3 <= n <= 6.

    keys    uint64[P]       Sorted base-five occupation labels.
    counts  uint64[P]       Raw cap determinant multiplicities.
    mass    longdouble[P]   Raw squared amplitude summed over all columns.
    norms   longdouble[b]   Depth-major chain lengths including deflation.
    blocks  longdouble[P,2,b,b]  G_w followed by unsymmetrized B_w.
    exact   longdouble[b,b]      Complete physical Gram matrix.

    Patterns are selected by raw determinant support, including patterns
    whose trial columns happen to have zero amplitude.
    """
    if type(n) is not int or not 3 <= n <= 6:
        raise ValueError("n must be an integer from 3 through 6")
    if key not in ("S", "J"):
        raise ValueError("key must be S or J")

    current = key == "J"
    u = 2 * n - 1
    cap = 3 if current else 4
    target = 3 if current else 0
    metric = _REAL(2 if current else 1)
    gram_factor = _REAL(8) / 25 if current else _REAL(1)

    shell = Shell(n)
    neutral = shell.states
    if not np.array_equal(states(n), neutral):
        raise ArithmeticError("independent neutral enumeration")

    filled = sum(9 << (4 * i) for i in range(n))
    f = (neutral == filled).astype(_REAL)
    if np.count_nonzero(f) != 1:
        raise ArithmeticError("filled determinant")

    if current:
        orbital, rp, jp = ex._current_sector(n, neutral)
        lower = rp.T.tocsr()
        initial = (jp @ f)[:, None]

        # Independent literal positive-charge seed.
        direct = np.zeros(len(orbital), dtype=_REAL)
        for i in range(n):
            word, sign = ex._toggle(filled, (4 * i + 3, 4 * i + 1))
            pos = int(np.searchsorted(orbital, word))
            if pos >= len(orbital) or int(orbital[pos]) != word:
                raise ArithmeticError("current seed determinant")
            direct[pos] += sign * _REAL(2 * i - n + 1) / 2

        _CHECK(initial[:, 0], direct, "positive-charge seed")

        def neutralize(x):
            return (-_REAL(2) / 5) * (lower @ x)

        anchor = shell.a * shell.current

    else:
        orbital = neutral
        rs, transfers, _ = ex._transfers(n, neutral, filled)
        _CHECK(shell.h(f) - u * f, -transfers[:, 0], "DF identity")

        seeds = [f]
        d = n * (n + 1) // 2
        for j, r in enumerate(rs[1:-1], start=1):
            dr = 2 * (n - 1 - r) + 1
            seeds.append(
                transfers[:, j]
                + (_REAL(dr) / _REAL(d - u)) * transfers[:, 0]
            )
        initial = np.column_stack(seeds)

        def neutralize(x):
            return x

        anchor = shell.a

    bits, labels, excitation = _occupations(n, orbital)
    if current:
        _, neutral_labels, _ = _occupations(n, neutral)
    else:
        neutral_labels = labels

    # Reuse only the explicit reference chain and symmetry machinery.
    bridge, d_op, casimir, h_raw = ex._raw_operators(n, orbital)
    keep = h_raw <= cap
    cap_rows = excitation <= cap

    if not np.array_equal(abs(bridge) @ h_raw, excitation):
        raise ArithmeticError("independent excitation enumeration")

    seed = bridge.T @ np.asarray(initial, dtype=_REAL)
    _CHECK(bridge @ seed, initial, "seed CAR bridge")

    pole, norms, dpole = ex._chains(seed, d_op, keep, metric)
    norms = np.asarray(norms, dtype=_REAL)

    width = ex._DEPTH * initial.shape[1]
    if pole.shape != (len(orbital), width) or norms.shape != (width,):
        raise ArithmeticError("depth-major chain dimensions")

    _finite(pole, "raw columns")
    _finite(norms, "chain lengths")
    if np.any(norms < 0):
        raise ArithmeticError("negative chain length")

    for history in norms.reshape(ex._DEPTH, -1).T:
        if history[0] <= ex._CUTOFF:
            raise ArithmeticError("zero initial direction")
        rejected = np.flatnonzero(history <= ex._CUTOFF)
        if rejected.size and np.any(history[rejected[0] + 1:] != 0):
            raise ArithmeticError("chain restarted after deflation")

    accepted = norms > ex._CUTOFF
    q = bridge @ pole

    if np.any(q[~cap_rows] != 0) or np.any(q[:, ~accepted] != 0):
        raise ArithmeticError("raw column support")

    _CHECK(
        metric * np.sum(q * q, axis=0, dtype=_REAL),
        accepted.astype(_REAL),
        "raw column normalization",
    )

    # The unrestricted ordinary insertion must agree with the independent
    # neutral Hamiltonian before applying the internal projector.
    nq = neutralize(q)
    _CHECK(
        neutralize(bridge @ dpole),
        shell.h(nq) - u * nq,
        "complete raw D insertion",
    )

    # Raw inventory includes every cap determinant, independent of q.
    keys, inverse, multiplicity = np.unique(
        labels[cap_rows], return_inverse=True, return_counts=True
    )
    inverse = inverse.ravel()
    branches = 2 if current else 1
    counts = multiplicity.astype(np.uint64) * np.uint64(branches)

    if not len(keys) or np.any(counts == 0):
        raise ArithmeticError("empty raw inventory")
    if np.any(keys[1:] <= keys[:-1]):
        raise ArithmeticError("unsorted pattern keys")

    expected = _combinatorial_counts(n, current)
    observed = {int(k): int(c) for k, c in zip(keys, counts)}
    if observed != dict(expected):
        raise ArithmeticError("particle-hole pattern multiplicities")

    # Accumulate squared amplitudes without binary64 weighted bincount.
    column_mass = np.zeros((len(keys), width), dtype=_REAL)
    np.add.at(column_mass, inverse, metric * q[cap_rows] ** 2)
    mass = column_mass.sum(axis=1, dtype=_REAL)

    _finite(mass, "raw pattern masses")
    if np.any(mass < 0) or not np.any(mass > 0):
        raise ArithmeticError("raw pattern mass support")

    _CHECK(
        column_mass.sum(axis=0, dtype=_REAL),
        accepted.astype(_REAL),
        "pattern mass by column",
    )
    _CHECK(mass.sum(), _REAL(np.count_nonzero(accepted)), "total raw mass")

    # Independently regroup amplitudes before the CAR coordinate change.
    raw_labels = np.asarray(abs(bridge).T @ labels, dtype=np.int64)
    raw_groups = np.searchsorted(keys, raw_labels[keep])
    if np.any(raw_groups >= len(keys)):
        raise ArithmeticError("raw pattern lookup")
    if not np.array_equal(keys[raw_groups], raw_labels[keep]):
        raise ArithmeticError("raw pattern assignment")

    mass_check = np.zeros(len(keys), dtype=_REAL)
    np.add.at(
        mass_check,
        raw_groups,
        metric * np.sum(pole[keep] ** 2, axis=1, dtype=_REAL),
    )
    _CHECK(mass, mass_check, "raw mass coordinate cross-check")

    # Complete internal projection. Projection may populate rows outside
    # the excitation cap while preserving every orbital occupation digit.
    projected = ex._project(n, casimir, target, pole)
    x = bridge @ projected
    dx = bridge @ (d_op @ projected)

    _CHECK(
        dx,
        bridge @ ex._project(n, casimir, target, dpole),
        "ordinary D and Casimir commutation",
    )

    # A second projection uses neutral positive-root incidence maps.
    c_neutral = sum(op.T @ op for op in shell.spin).tocsr()
    psi = ex._project(n, c_neutral, target, nq)
    _CHECK(neutralize(x), psi, "neutral projection intertwiner")
    _CHECK(psi[:, 0] * norms[0], anchor, "absolute seed normalization")

    if current:
        _CHECK(rp @ (lower @ x), 2 * x, "adjoint ladder normalization")

    dpsi = shell.h(psi) - u * psi
    _CHECK(neutralize(dx), dpsi, "complete projected D insertion")

    for vector in (psi, dpsi):
        for error, name in zip(
            shell.differences(vector, key),
            ("orbital Casimir", "internal Casimir", "particle-hole parity"),
        ):
            _ZERO(error, name)

    # Verify absence of projected LEFT support before omitting labels.
    # The right insertion is allowed to populate additional labels.
    outside = ~np.isin(labels, keys)
    neutral_outside = ~np.isin(neutral_labels, keys)

    if np.any(x[outside] != 0) or np.any(psi[neutral_outside] != 0):
        raise ArithmeticError("projected support outside raw patterns")

    # Primary route: complete weighted action on the original raw columns,
    # followed by the full internal projector. Never restrict its image
    # to the generation cap, even when the excitation increases by two.
    weights = _quadrature(n)
    star_q = _star(n, bits, orbital, weights, q)
    y = bridge @ ex._project(
        n, casimir, target, bridge.T @ star_q
    )

    # Alternative route: projected neutral columns, positive pair channels.
    star_psi = _neutral_star(shell, weights, psi)
    _CHECK(
        neutralize(star_q),
        _neutral_star(shell, weights, nq),
        "unprojected weighted insertion",
    )
    _CHECK(neutralize(y), star_psi, "projected weighted insertion")

    # Verify commutation in the original charge space as well.
    _CHECK(
        y,
        _star(n, bits, orbital, weights, x),
        "weighted insertion and Casimir commutation",
    )

    exact = np.asarray(psi.T @ psi, dtype=_REAL)
    full_b = psi.T @ dpsi

    _psd(exact, "complete Gram")
    _CHECK(full_b, full_b.T, "complete D symmetry")
    _psd(full_b + u * exact, "complete H")

    if exact[0, 0] <= 0:
        raise ArithmeticError("zero projected seed")
    if exact.shape != (width, width):
        raise ArithmeticError("complete Gram dimensions")

    _CHECK(exact, gram_factor * (x.T @ x), "charge Gram normalization")
    _CHECK(full_b, gram_factor * (x.T @ dx), "charge D normalization")

    # These identities concern matrix elements between the original
    # angular-momentum columns. D_star and D need not agree as vectors.
    _CHECK(psi.T @ star_psi, full_b, "angular quadrature insertion")
    _CHECK(
        gram_factor * (x.T @ y),
        full_b,
        "charge angular quadrature insertion",
    )

    blocks = np.zeros((len(keys), 2, width, width), dtype=_REAL)

    for index, code in enumerate(keys):
        left = labels == code
        nleft = neutral_labels == code

        # Restrict rows only after the entire right action is available.
        # No independent restriction is imposed on the input to D_star.
        xw = x[left]
        yw = y[left]
        qw = q[left]

        gw = gram_factor * (xw.T @ xw)
        bw = gram_factor * (xw.T @ yw)

        _psd(gw, "pattern Gram")
        _finite(bw, "pattern D insertion")

        # Equivalent one-sided projection using the unprojected left
        # amplitudes. The occupation mask commutes with internal rotations.
        _CHECK(gw, gram_factor * (qw.T @ xw), "raw-left pattern Gram")
        _CHECK(bw, gram_factor * (qw.T @ yw), "raw-left pattern D")

        # Independent neutral contractions check every matrix entry,
        # including the orientation of nonsymmetric off-diagonal entries.
        zw = psi[nleft]
        _CHECK(gw, zw.T @ zw, "neutral pattern Gram")
        _CHECK(bw, zw.T @ star_psi[nleft], "neutral pattern D")

        _CHECK(
            mass[index],
            metric * np.sum(qw * qw, dtype=_REAL),
            "pattern mass",
        )

        if mass[index] == 0:
            _ZERO(gw, "zero-mass pattern Gram")
            _ZERO(bw, "zero-mass pattern D")

        blocks[index, 0] = gw
        blocks[index, 1] = bw

    _finite(blocks, "pattern matrices")
    if not np.any(blocks[:, 0] != 0):
        raise ArithmeticError("empty projected Gram contributions")

    sum_g = blocks[:, 0].sum(axis=0, dtype=_REAL)
    sum_b = blocks[:, 1].sum(axis=0, dtype=_REAL)

    _CHECK(sum_g, exact, "pattern Gram partition")
    _CHECK(sum_b, full_b, "pattern partition versus complete single D")
    _CHECK(sum_b, sum_b.T, "summed D symmetry")
    _CHECK(
        sum_b + u * sum_g,
        psi.T @ shell.h(psi),
        "absolute Hamiltonian partition",
    )

    # Individual B_w remain unsymmetrized. Neither their symmetry nor
    # their positivity follows from the full Hamiltonian identities.
    return {
        "keys": keys.astype(np.uint64, copy=False),
        "counts": counts,
        "mass": mass,
        "norms": norms,
        "blocks": blocks,
        "exact": exact,
    }
