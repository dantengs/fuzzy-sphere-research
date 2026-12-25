#!/usr/bin/env python3
"""Small-N four-flavour exact-L oracle and non-materializing DQCP census.

This is deliberately an oracle, not a production backend.  It constructs
highest-weight states as the kernel of L_+ in an m-scheme Slater basis and
projects explicitly constructed, normalized pair-channel scalars into that
space.  The same file also counts exact-L multiplicities without constructing
the basis, which is cheap enough for the N=9 q00 DQCP preflight.

All angular-momentum arguments prefixed by ``two_`` are doubled integers.
Modes are flavour-major: mode = flavour * nm + orbital, with orbital magnetic
quantum number two_m = 2 * orbital - (nm - 1).
"""

from __future__ import annotations

import argparse
import functools
import itertools
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np


MODEL_ID = "so5_dqcp_sp4_half_filled"
NF = 4
KNOWN_Q00_M0_DIMENSIONS = {
    6: 23_096,
    7: 237_884,
    8: 2_594_212,
    9: 29_549_824,
    10: 348_468_960,
    11: 4_226_944_256,
}
KNOWN_N9_DISCRETE_SECTOR_1_M0_DIMENSION = 942_277


def _phase(power: int) -> float:
    return -1.0 if power & 1 else 1.0


@functools.lru_cache(maxsize=None)
def _logfact(n: int) -> float:
    if n < 0:
        return math.inf
    return math.lgamma(n + 1)


@functools.lru_cache(maxsize=None)
def wigner3j(
    j1: int, j2: int, j3: int, m1: int, m2: int, m3: int
) -> float:
    """Wigner 3j symbol with doubled-integer arguments."""

    if m1 + m2 + m3 != 0 or abs(m1) > j1 or abs(m2) > j2 or abs(m3) > j3:
        return 0.0
    if (j1 + j2 + j3) & 1 or j3 > j1 + j2 or j3 < abs(j1 - j2):
        return 0.0
    parts = (j1 + m1, j1 - m1, j2 + m2, j2 - m2, j3 + m3, j3 - m3)
    if any(part & 1 for part in parts):
        return 0.0
    a = (j1 + j2 - j3) // 2
    b = (j1 - j2 + j3) // 2
    c = (-j1 + j2 + j3) // 2
    if min(a, b, c) < 0 or (j1 - j2 - m3) & 1:
        return 0.0
    triangle = _logfact(a) + _logfact(b) + _logfact(c) - _logfact(
        (j1 + j2 + j3) // 2 + 1
    )
    numerator = sum(_logfact(part // 2) for part in parts)
    prefactor = _phase((j1 - j2 - m3) // 2) * math.exp(
        0.5 * (triangle + numerator)
    )
    zb = (j1 - m1) // 2
    zc = (j2 + m2) // 2
    zd = (j3 - j2 + m1) // 2
    ze = (j3 - j1 - m2) // 2
    total = 0.0
    for z in range(max(0, -zd, -ze), min(a, zb, zc) + 1):
        total += _phase(z) * math.exp(
            -(
                _logfact(z)
                + _logfact(a - z)
                + _logfact(zb - z)
                + _logfact(zc - z)
                + _logfact(zd + z)
                + _logfact(ze + z)
            )
        )
    return prefactor * total


@functools.lru_cache(maxsize=None)
def clebsch_gordan(
    j1: int, m1: int, j2: int, m2: int, total_j: int, total_m: int
) -> float:
    """Clebsch-Gordan coefficient with doubled-integer arguments."""

    if m1 + m2 != total_m:
        return 0.0
    return (
        _phase((j1 - j2 + total_m) // 2)
        * math.sqrt(total_j + 1.0)
        * wigner3j(j1, j2, total_j, m1, m2, -total_m)
    )


def mode_index(nm: int, flavour: int, orbital: int) -> int:
    if not (0 <= flavour < NF and 0 <= orbital < nm):
        raise ValueError("flavour or orbital out of range")
    return flavour * nm + orbital


def two_m(nm: int, orbital: int) -> int:
    return 2 * orbital - (nm - 1)


def state_two_m(nm: int, state: int) -> int:
    value = 0
    bits = state
    while bits:
        low = bits & -bits
        mode = low.bit_length() - 1
        value += two_m(nm, mode % nm)
        bits ^= low
    return value


def state_flavour_counts(nm: int, state: int) -> tuple[int, int, int, int]:
    mask = (1 << nm) - 1
    return tuple(((state >> (flavour * nm)) & mask).bit_count() for flavour in range(NF))


def m_scheme_basis(
    nm: int,
    particles: int,
    two_M: int | None = None,
    flavour_counts: tuple[int, int, int, int] | None = None,
) -> tuple[int, ...]:
    """Enumerate a small m-scheme Slater basis in increasing bitmask order."""

    modes = NF * nm
    if not (0 <= particles <= modes):
        raise ValueError("particles out of range")
    if flavour_counts is not None:
        if len(flavour_counts) != NF or sum(flavour_counts) != particles:
            raise ValueError("flavour_counts must contain four occupancies summing to particles")
        if any(count < 0 or count > nm for count in flavour_counts):
            raise ValueError("flavour occupancy out of range")
    result: list[int] = []
    for occupied in itertools.combinations(range(modes), particles):
        state = sum(1 << mode for mode in occupied)
        if two_M is not None and state_two_m(nm, state) != two_M:
            continue
        if flavour_counts is not None and state_flavour_counts(nm, state) != flavour_counts:
            continue
        result.append(state)
    return tuple(result)


Operator = tuple[bool, int]
Term = tuple[float, tuple[Operator, ...]]


def apply_operator_string(state: int, operators: Sequence[Operator]) -> tuple[int, int]:
    """Apply a written operator product; the rightmost operator acts first.

    ``(True, p)`` denotes c_p^dagger and ``(False, p)`` denotes c_p.  The
    occupation-basis convention is the ascending creation-operator product,
    and the returned sign is therefore ``(-1)^number-of-occupied-lower-modes``
    at each action.
    """

    sign = 1
    for dagger, orbital in reversed(operators):
        bit = 1 << orbital
        occupied = bool(state & bit)
        if dagger == occupied:
            return 0, 0
        if (state & (bit - 1)).bit_count() & 1:
            sign = -sign
        state = state | bit if dagger else state & ~bit
    return state, sign


def operator_matrix(
    source: Sequence[int], target: Sequence[int], terms: Iterable[Term]
) -> np.ndarray:
    target_index = {state: row for row, state in enumerate(target)}
    matrix = np.zeros((len(target), len(source)), dtype=float)
    materialized_terms = tuple(terms)
    for column, state in enumerate(source):
        for coefficient, operators in materialized_terms:
            output, sign = apply_operator_string(state, operators)
            if sign:
                row = target_index.get(output)
                if row is not None:
                    matrix[row, column] += coefficient * sign
    return matrix


def angular_momentum_raising_terms(nm: int) -> tuple[Term, ...]:
    two_j = nm - 1
    jj = 0.25 * two_j * (two_j + 2)
    terms: list[Term] = []
    for flavour in range(NF):
        for orbital in range(nm - 1):
            m = 0.5 * two_m(nm, orbital)
            coefficient = math.sqrt(jj - m * (m + 1.0))
            terms.append(
                (
                    coefficient,
                    (
                        (True, mode_index(nm, flavour, orbital + 1)),
                        (False, mode_index(nm, flavour, orbital)),
                    ),
                )
            )
    return tuple(terms)


def raising_matrix(
    nm: int,
    particles: int,
    two_M: int,
    flavour_counts: tuple[int, int, int, int] | None = None,
) -> tuple[tuple[int, ...], tuple[int, ...], np.ndarray]:
    source = m_scheme_basis(nm, particles, two_M, flavour_counts)
    target = m_scheme_basis(nm, particles, two_M + 2, flavour_counts)
    return source, target, operator_matrix(source, target, angular_momentum_raising_terms(nm))


@dataclass(frozen=True)
class HighestWeightBasis:
    nm: int
    particles: int
    two_L: int
    states: tuple[int, ...]
    coefficients: np.ndarray
    raising_residual: float

    @property
    def multiplicity(self) -> int:
        return self.coefficients.shape[1]


def _canonicalize_columns(matrix: np.ndarray, tolerance: float = 1e-12) -> np.ndarray:
    result = matrix.copy()
    for column in range(result.shape[1]):
        significant = np.flatnonzero(np.abs(result[:, column]) > tolerance)
        if significant.size and result[significant[0], column] < 0:
            result[:, column] *= -1
    return result


def highest_weight_basis(
    nm: int,
    particles: int,
    two_L: int,
    flavour_counts: tuple[int, int, int, int] | None = None,
) -> HighestWeightBasis:
    """Return an orthonormal exact-L highest-weight basis as ker(L_+)."""

    if two_L < 0:
        raise ValueError("two_L must be non-negative")
    source, _, raising = raising_matrix(nm, particles, two_L, flavour_counts)
    if raising.shape[0] == 0:
        nullspace = np.eye(len(source))
    elif raising.shape[1] == 0:
        nullspace = np.zeros((0, 0))
    else:
        _, singular_values, vh = np.linalg.svd(raising, full_matrices=True)
        scale = singular_values[0] if singular_values.size else 1.0
        tolerance = max(raising.shape) * np.finfo(float).eps * max(scale, 1.0)
        rank = int(np.count_nonzero(singular_values > tolerance))
        nullspace = vh[rank:, :].T
    nullspace = _canonicalize_columns(nullspace)
    residual = float(np.linalg.norm(raising @ nullspace))
    return HighestWeightBasis(nm, particles, two_L, source, nullspace, residual)


def l2_matrix_from_m_scheme(
    nm: int,
    particles: int,
    two_M: int,
    flavour_counts: tuple[int, int, int, int] | None = None,
) -> tuple[tuple[int, ...], np.ndarray]:
    """Build L^2 = L_- L_+ + L_z(L_z+1) in a fixed-M basis."""

    source, _, raising = raising_matrix(nm, particles, two_M, flavour_counts)
    magnetic = 0.5 * two_M
    l2 = raising.T @ raising + magnetic * (magnetic + 1.0) * np.eye(len(source))
    return source, l2


def l2_selected_basis(
    nm: int,
    particles: int,
    two_L: int,
    flavour_counts: tuple[int, int, int, int] | None = None,
    tolerance: float = 2e-10,
) -> tuple[tuple[int, ...], np.ndarray]:
    """Independent m-scheme exact-L selection by diagonalizing L^2."""

    states, l2 = l2_matrix_from_m_scheme(nm, particles, two_L, flavour_counts)
    values, vectors = np.linalg.eigh(l2)
    angular = 0.5 * two_L
    target = angular * (angular + 1.0)
    selected = np.flatnonzero(np.abs(values - target) <= tolerance)
    return states, _canonicalize_columns(vectors[:, selected])


def pair_creation_terms(
    nm: int,
    flavours: tuple[int, int],
    two_J: int,
    two_M: int,
) -> tuple[Term, ...]:
    """Normalized A^dagger_(ab;JM) terms for an unordered flavour pair.

    A^dagger = 1/sqrt(1+delta_ab) sum CG(jm1,jm2|JM)
                c^dagger_(a,m1) c^dagger_(b,m2).

    For a=b this has unit norm in Pauli-allowed channels and vanishes in the
    forbidden channels.  For a<b it has unit norm for every allowed J,M.
    """

    first, second = flavours
    if not (0 <= first <= second < NF):
        raise ValueError("flavours must be an unordered pair 0 <= a <= b < 4")
    two_j = nm - 1
    if two_J < 0 or two_J > 2 * two_j or (two_J & 1):
        raise ValueError("two_J must represent an integer pair angular momentum")
    if abs(two_M) > two_J or ((two_J - two_M) & 1):
        raise ValueError("two_M is not a component of two_J")
    normalization = math.sqrt(2.0) if first == second else 1.0
    terms: list[Term] = []
    for orbital1 in range(nm):
        m1 = two_m(nm, orbital1)
        for orbital2 in range(nm):
            if first == second and orbital1 == orbital2:
                continue
            m2 = two_m(nm, orbital2)
            coefficient = clebsch_gordan(two_j, m1, two_j, m2, two_J, two_M)
            if abs(coefficient) <= 1e-15:
                continue
            terms.append(
                (
                    coefficient / normalization,
                    (
                        (True, mode_index(nm, first, orbital1)),
                        (True, mode_index(nm, second, orbital2)),
                    ),
                )
            )
    return tuple(terms)


def pair_creation_matrix(
    nm: int,
    particles: int,
    two_M_sector: int,
    flavours: tuple[int, int],
    two_J: int,
    pair_two_M: int,
    flavour_counts: tuple[int, int, int, int] | None = None,
) -> np.ndarray:
    """Matrix of A^dagger from the (n-2,M-Mpair) to the (n,M) sector."""

    if particles < 2:
        raise ValueError("pair creation requires at least two target particles")
    target = m_scheme_basis(nm, particles, two_M_sector, flavour_counts)
    source_counts = None
    if flavour_counts is not None:
        counts = list(flavour_counts)
        counts[flavours[0]] -= 1
        counts[flavours[1]] -= 1
        if min(counts) < 0:
            return np.zeros((len(target), 0))
        source_counts = tuple(counts)
    source = m_scheme_basis(
        nm, particles - 2, two_M_sector - pair_two_M, source_counts
    )
    return operator_matrix(
        source, target, pair_creation_terms(nm, flavours, two_J, pair_two_M)
    )


def scalar_pair_transfer_matrix(
    nm: int,
    particles: int,
    two_M_sector: int,
    left_pair: tuple[int, int],
    right_pair: tuple[int, int],
    two_J: int,
    flavour_counts: tuple[int, int, int, int] | None = None,
) -> tuple[tuple[int, ...], np.ndarray]:
    """Matrix of sum_M A^dagger_left(JM) A_right(JM).

    With fixed flavour occupancies, a transfer is representable within one
    block only when left_pair and right_pair change the counts identically.
    The unrestricted-particle-number sector is the intended oracle path.
    """

    if flavour_counts is not None and sorted(left_pair) != sorted(right_pair):
        raise ValueError("cross-pair transfer changes fixed flavour occupancies")
    basis = m_scheme_basis(nm, particles, two_M_sector, flavour_counts)
    result = np.zeros((len(basis), len(basis)), dtype=float)
    for pair_two_M in range(-two_J, two_J + 1, 2):
        left = pair_creation_matrix(
            nm,
            particles,
            two_M_sector,
            left_pair,
            two_J,
            pair_two_M,
            flavour_counts,
        )
        right = pair_creation_matrix(
            nm,
            particles,
            two_M_sector,
            right_pair,
            two_J,
            pair_two_M,
            flavour_counts,
        )
        if left.shape[1] != right.shape[1]:
            # In the unrestricted sector both sources are the same basis.  A
            # fixed-flavour cross transfer instead needs rectangular sectors.
            raise ValueError("pair channels have incompatible source sectors")
        result += left @ right.T
    return basis, result


def scalar_pair_projector_matrix(
    nm: int,
    particles: int,
    two_M_sector: int,
    two_J: int,
    flavour_pairs: Sequence[tuple[int, int]] | None = None,
    flavour_counts: tuple[int, int, int, int] | None = None,
) -> tuple[tuple[int, ...], np.ndarray]:
    """Positive scalar sum_(a<=b,M) A^dagger_(ab;JM) A_(ab;JM)."""

    pairs = (
        tuple(itertools.combinations_with_replacement(range(NF), 2))
        if flavour_pairs is None
        else tuple(flavour_pairs)
    )
    basis = m_scheme_basis(nm, particles, two_M_sector, flavour_counts)
    result = np.zeros((len(basis), len(basis)), dtype=float)
    for pair in pairs:
        _, channel = scalar_pair_transfer_matrix(
            nm,
            particles,
            two_M_sector,
            pair,
            pair,
            two_J,
            flavour_counts,
        )
        result += channel
    return basis, result


def project_to_exact_l(operator: np.ndarray, basis: HighestWeightBasis) -> np.ndarray:
    if operator.shape != (len(basis.states), len(basis.states)):
        raise ValueError("operator is not expressed in the highest-weight m-scheme block")
    return basis.coefficients.T @ operator @ basis.coefficients


@functools.lru_cache(maxsize=None)
def one_flavour_weight_dimensions(nm: int, particles: int) -> dict[int, int]:
    """Counts for one flavour and fixed occupancy, keyed by doubled M."""

    if not (0 <= particles <= nm):
        return {}
    result: dict[int, int] = {}
    for occupied in itertools.combinations(range(nm), particles):
        magnetic = sum(two_m(nm, orbital) for orbital in occupied)
        result[magnetic] = result.get(magnetic, 0) + 1
    return result


def _convolve_weights(left: Mapping[int, int], right: Mapping[int, int]) -> dict[int, int]:
    result: dict[int, int] = {}
    for first_m, first_count in left.items():
        for second_m, second_count in right.items():
            magnetic = first_m + second_m
            result[magnetic] = result.get(magnetic, 0) + first_count * second_count
    return result


def fixed_flavour_weight_dimensions(
    nm: int, flavour_counts: tuple[int, int, int, int]
) -> dict[int, int]:
    if len(flavour_counts) != NF or any(count < 0 or count > nm for count in flavour_counts):
        raise ValueError("invalid four-flavour occupancies")
    result: dict[int, int] = {0: 1}
    for count in flavour_counts:
        result = _convolve_weights(result, one_flavour_weight_dimensions(nm, count))
    return result


def dqcp_q00_weight_dimensions(nm: int) -> dict[int, int]:
    """Half-filled DQCP q00 counts: n0=n2, n1=n3, sum n_f=2N."""

    result: dict[int, int] = {}
    for first_count in range(nm + 1):
        second_count = nm - first_count
        block = fixed_flavour_weight_dimensions(
            nm, (first_count, second_count, first_count, second_count)
        )
        for magnetic, count in block.items():
            result[magnetic] = result.get(magnetic, 0) + count
    return result


def dqcp_q00_weight_dimensions_mode_dp(nm: int) -> dict[int, int]:
    """Independent per-mode DP for the same half-filled q00 M counts.

    Unlike :func:`dqcp_q00_weight_dimensions`, this counter never fixes four
    flavour occupancies and convolves their orbital polynomials.  It instead
    walks all 4N modes and tracks (particle number, q1, q2, two_M), providing an
    algorithmically independent N=9 check.
    """

    target_particles = 2 * nm
    counts: dict[tuple[int, int, int, int], int] = {(0, 0, 0, 0): 1}
    for flavour in range(NF):
        charge1 = 1 if flavour == 0 else -1 if flavour == 2 else 0
        charge2 = 1 if flavour == 1 else -1 if flavour == 3 else 0
        for orbital in range(nm):
            magnetic_increment = two_m(nm, orbital)
            updated = dict(counts)
            for (particles, q1, q2, magnetic), count in counts.items():
                if particles >= target_particles:
                    continue
                key = (
                    particles + 1,
                    q1 + charge1,
                    q2 + charge2,
                    magnetic + magnetic_increment,
                )
                updated[key] = updated.get(key, 0) + count
            counts = updated
    return {
        magnetic: count
        for (particles, q1, q2, magnetic), count in counts.items()
        if particles == target_particles and q1 == 0 and q2 == 0
    }


def unrestricted_weight_dimensions(nm: int, particles: int) -> dict[int, int]:
    """Four-flavour fixed-particle counts without flavour-charge constraints."""

    counts: dict[tuple[int, int], int] = {(0, 0): 1}
    for _ in range(NF):
        updated: dict[tuple[int, int], int] = {}
        for used, magnetic in counts:
            base_count = counts[(used, magnetic)]
            for add in range(nm + 1):
                if used + add > particles:
                    break
                for add_m, add_count in one_flavour_weight_dimensions(nm, add).items():
                    key = (used + add, magnetic + add_m)
                    updated[key] = updated.get(key, 0) + base_count * add_count
        counts = updated
    return {magnetic: count for (used, magnetic), count in counts.items() if used == particles}


def exact_l_multiplicities(weight_dimensions: Mapping[int, int]) -> dict[int, int]:
    """SU(2) highest-weight multiplicities d_L = D(M=L)-D(M=L+1)."""

    if not weight_dimensions:
        return {}
    for magnetic, count in weight_dimensions.items():
        if count != weight_dimensions.get(-magnetic, 0):
            raise ValueError("M-counts are not reflection symmetric")
    parities = {magnetic & 1 for magnetic, count in weight_dimensions.items() if count}
    if len(parities) != 1:
        raise ValueError("M-counts mix integer and half-integer total angular momentum")
    parity = next(iter(parities))
    maximum = max(abs(magnetic) for magnetic, count in weight_dimensions.items() if count)
    result = {
        two_L: weight_dimensions.get(two_L, 0) - weight_dimensions.get(two_L + 2, 0)
        for two_L in range(parity, maximum + 1, 2)
    }
    if any(value < 0 for value in result.values()):
        raise ValueError("negative exact-L multiplicity")
    return {two_L: value for two_L, value in result.items() if value}


def build_preflight(nm: int) -> dict[str, object]:
    if nm < 2 or nm > 11:
        raise ValueError("validated preflight range is N=2..11")
    weights = dqcp_q00_weight_dimensions(nm)
    independent_weights = dqcp_q00_weight_dimensions_mode_dp(nm)
    if independent_weights != weights:
        raise AssertionError("flavour-convolution and per-mode q00 counters disagree")
    multiplicities = exact_l_multiplicities(weights)
    m0_dimension = weights.get(0, 0)
    reference = KNOWN_Q00_M0_DIMENSIONS.get(nm)
    if reference is not None and reference != m0_dimension:
        raise AssertionError(
            f"q00 M=0 reference mismatch at N={nm}: {m0_dimension} != {reference}"
        )
    total_weight_dimension = sum(weights.values())
    reconstructed = sum(
        multiplicity * (two_L + 1) for two_L, multiplicity in multiplicities.items()
    )
    if reconstructed != total_weight_dimension:
        raise AssertionError("exact-L multiplicities do not reconstruct the q00 Hilbert space")
    rows = []
    for two_L, multiplicity in multiplicities.items():
        rows.append(
            {
                "two_L": two_L,
                "L": two_L / 2,
                "exact_L_highest_weight_dimension": multiplicity,
                "q00_M0_to_exact_L_ratio": m0_dimension / multiplicity,
            }
        )
    return {
        "schema_version": "dqcp-four-flavour-exact-l-preflight/v1",
        "model_id": MODEL_ID,
        "nm": nm,
        "nf": NF,
        "ne": 2 * nm,
        "sector": "q00 additive constraints only: n0=n2, n1=n3",
        "m_scheme_M0_dimension": m0_dimension,
        "registered_reference_dimension": reference,
        "reference_dimension_checked": reference is not None,
        "independent_counter_agreement": True,
        "counter_methods": ["fixed-flavour convolution", "per-mode charge DP"],
        "registered_discrete_sector_1_M0_dimension": (
            KNOWN_N9_DISCRETE_SECTOR_1_M0_DIMENSION if nm == 9 else None
        ),
        "discrete_sector_comparison_valid_in_this_artifact": False,
        "discrete_exact_L_companion_artifact": (
            "discrete_exact_l_census_n9.json" if nm == 9 else None
        ),
        "all_M_dimension": total_weight_dimension,
        "multiplet_reconstruction_dimension": reconstructed,
        "exact_L_rows": rows,
        "backend_ready": False,
        "benefit_evidence_ready": True,
        "comparison_scope": (
            "dimension census only; excludes discrete P/X/Ry projection, SO(5) "
            "irrep/copy labels, Hamiltonian construction, matvec timing, and memory timing"
        ),
        "discrete_sector_warning": (
            "This additive-charge artifact cannot divide the registered N=9 sector-1 "
            "M=0 dimension by an unprojected exact-L multiplicity. The companion "
            "discrete_exact_l_census_n9.json performs the required fixed-L C/D8 "
            "character projection and supplies the like-for-like result."
        ),
        "missing_invariant": (
            "No four-flavour CFP/reduced-tensor implementation has yet shown that the "
            "J-coupled GetDenIntTerms+GetPairIntTerms matrix equals the authoritative "
            "m-scheme DQCP matrix in every tested (L,SO(5),discrete) block, including "
            "M-independence, cross-pair-transfer phases, multiplicity/copy indices, "
            "and rectangular inter-sector operator orientation."
        ),
    }


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nm", type=int, required=True, help="number of orbital m values")
    parser.add_argument("--output", type=Path, help="optional JSON output path")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    payload = build_preflight(args.nm)
    rendered = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
