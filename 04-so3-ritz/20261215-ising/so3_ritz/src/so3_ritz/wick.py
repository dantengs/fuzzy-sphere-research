"""Exact projected Wick moments for the SO(3) Ritz calculation.

The pole fills flavors 0 and 3 at every orbital. With y = cos(theta/2)^2
and z = tan(theta/2), the overlap is y**n. Wick contractions below are
divided by this overlap before angular integration.

All returned moments retain the raw seed normalization. The Krylov
operator is C = H/(2*n - 1) - I at g = 1.

For a rank-two scalar space, the second Ritz vector is proportional to
(C - kappa_minus * I) |A>, where kappa_minus is the lower Ritz root.
Root selection and numerical rank decisions belong to the solver.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, prod
from typing import NamedTuple

from .orbitals import orbital

__all__ = ("moments",)


# Occupied flavor -> (tangent flavor, rotation sign).
_POLE = {0: (2, -1), 3: (1, 1)}
_PAIRS = tuple(combinations(range(4), 2))
_SINGLET = ((0, 3), (1, 2))


class _Term(NamedTuple):
    """A normal-ordered vertex with coefficient weight * z**power.

    Annihilator labels are listed before their reversal in the operator.
    For example, ((a,b), (c,d)) means a^dagger b^dagger d c.
    Charge supplies the additional sign for a parallel J insertion.
    """

    creators: tuple[int, ...]
    annihilators: tuple[int, ...]
    weight: int
    power: int = 0
    charge: int = 1


def _vertex(letter, left):
    """Expand one vertex into flavor monomials."""
    if letter == "J":
        for i, (t, eps) in _POLE.items():
            if left:
                yield _Term((i,), (t,), 1, 0, eps)
            else:
                # On |RF>, the rotated flip reduces to
                # (c_t^dagger - eps*z*c_i^dagger) c_i.
                yield _Term((t,), (i,), 1, 0, eps)
                yield _Term((i,), (i,), -eps, 1, eps)
        return

    if letter not in ("H", "T"):
        raise ValueError("Unknown contact vertex")

    for a, b in product(_PAIRS, repeat=2):
        pairing = int(a in _SINGLET and b in _SINGLET)

        # H = 2 I_pair - |Omega><Omega|, Omega = 03 + 12.
        # T is T' with its entire orbital weight supplied by orbital().
        weight = 2 * int(a == b) - pairing if letter == "H" else pairing
        if weight:
            yield _Term(a, b, weight)


def _entry(row, column):
    """Return the integer coefficient and z degree of one contraction.

    Rows are creators and columns are annihilators. The entry is rho
    for a creator in the same or an earlier vertex, and rho - I for
    a creator in a later vertex.
    """
    u, f = row
    v, g = column

    if f == g:
        return int(f in _POLE) - int(u > v), 0

    if f in _POLE:
        tangent, eps = _POLE[f]
        if g == tangent:
            return eps, 1

    return 0, 0


def _pairings(rows, columns):
    """Enumerate nonzero determinant terms by cofactor expansion.

    Moving annihilator blocks past later creators and reversing the
    block order gives two identical parity factors. They cancel.
    The remaining sign is the permutation sign, with the backward CAR
    subtraction already included in each matrix entry.
    """
    path = []

    def expand(r, available, sign, power):
        if not available:
            yield tuple(sorted(path)), sign, power
            return

        row = rows[r]
        for j, column in enumerate(available):
            weight, degree = _entry(row, column)
            if not weight:
                continue

            # Removing column j in the first remaining row gives (-1)^j.
            if j % 2:
                weight = -weight

            path.append((row[0], column[0]))
            rest = available[:j] + available[j + 1:]
            yield from expand(r + 1, rest, sign * weight, power + degree)
            path.pop()

    yield from expand(0, columns, 1, 0)


@lru_cache(maxsize=None)
def _diagrams(word):
    """Collect signed flavor polynomials before evaluating any orbitals.

    Polynomial keys are (z degree, parallel). False denotes the ordinary
    contact or Jx response. True denotes the signed parallel J response.
    The returned immutable graph expansion is independent of n.
    """
    choices = [
        tuple(_vertex(letter, pos == 0))
        for pos, letter in enumerate(word)
    ]
    current = word.startswith("J")
    directed = defaultdict(Counter)

    # The empty Cartesian product gives the identity word.
    for vertices in product(*choices):
        rows = tuple(
            (u, f)
            for u, vertex in enumerate(vertices)
            for f in vertex.creators
        )
        columns = tuple(
            (v, g)
            for v, vertex in enumerate(vertices)
            for g in vertex.annihilators
        )

        factor = prod(vertex.weight for vertex in vertices)
        shift = sum(vertex.power for vertex in vertices)
        charge = prod(vertex.charge for vertex in vertices)

        for edges, sign, power in _pairings(rows, columns):
            degree = power + shift
            weight = factor * sign
            counts = directed[edges]
            counts[degree, False] += weight

            if current:
                # The conjugate endpoint phases cancel.
                counts[degree, True] += weight * charge

    # Chronology has already entered all Wick signs. The remaining
    # orbital sum is invariant under relabeling identical vertices.
    relabelings = tuple(
        p for p in permutations(range(len(word)))
        if all(word[i] == word[p[i]] for i in range(len(word)))
    )

    reduced = defaultdict(Counter)
    for edges, counts in directed.items():
        key = min(
            tuple(sorted((p[u], p[v]) for u, v in edges))
            for p in relabelings
        )
        # Counter.update preserves negative coefficients.
        reduced[key].update(counts)

    result = []
    for edges, counts in reduced.items():
        terms = tuple(
            (key, weight)
            for key, weight in sorted(counts.items())
            if weight
        )
        if terms:
            result.append((edges, terms))

    return tuple(result)


def _project(n, word):
    """Return ordinary, x-weighted ordinary, and parallel integrals.

    The measure is 6*y*(1-y) dy, x = 2*y - 1. Combine every graph at
    fixed n before checking the polynomial or integrating its terms.
    """
    polynomial = defaultdict(Fraction)

    for edges, terms in _diagrams(word):
        spatial = orbital(n, word, edges)
        if type(spatial) not in (int, Fraction):
            raise TypeError("Orbital contraction must be exact")

        for key, weight in terms:
            polynomial[key] += weight * spatial

    ordinary = Fraction(0)
    x_ordinary = Fraction(0)
    parallel = Fraction(0)

    for (degree, signed), coefficient in polynomial.items():
        if not coefficient:
            continue
        if degree % 2:
            raise ArithmeticError("Uncancelled odd Wick power")

        h = degree // 2
        if h > n:
            raise ArithmeticError("Uncancelled Wick power above overlap degree")

        # y**n z**(2h) = y**(n-h) (1-y)**h.
        # 6 B(n-h+2,h+2) = 6 / ((n+3) binom(n+2,h+1)).
        # The same beta distribution has mean x = (n-2h)/(n+4).
        beta = Fraction(6, (n + 3) * comb(n + 2, h + 1))
        value = coefficient * beta

        if signed:
            parallel += value
        else:
            ordinary += value
            x_ordinary += value * Fraction(n - 2 * h, n + 4)

    return ordinary, x_ordinary, parallel


def _pack(n, raw):
    """Convert H moments to C moments and check exact positivity."""
    unit = 2 * n - 1
    scaled = [value / unit**k for k, value in enumerate(raw)]

    shifted = tuple(
        sum(
            (
                (-1)**(r - k) * comb(r, k) * scaled[k]
                for k in range(r + 1)
            ),
            Fraction(0),
        )
        for r in range(len(scaled))
    )

    m0, m1 = shifted[:2]
    if m0 <= 0:
        raise ArithmeticError("Nonpositive projected seed norm")

    # The g=1 pair matrix is positive semidefinite.
    # Accordingly H/U = C + I is positive semidefinite.
    if m0 + m1 < 0:
        raise ArithmeticError("Negative projected Hamiltonian form")

    if len(shifted) == 2:
        return m0, m1

    m2, m3 = shifted[2:]
    determinant = m0 * m2 - m1 * m1
    if m2 < 0 or determinant < 0:
        raise ArithmeticError("Indefinite projected Gram matrix")

    if determinant == 0 and m0 * m3 != m1 * m2:
        raise ArithmeticError("Inconsistent singular Krylov moments")

    h00 = m0 + m1
    h01 = m1 + m2
    h11 = m2 + m3
    if h11 < 0 or h00 * h11 < h01 * h01:
        raise ArithmeticError("Indefinite projected Hamiltonian matrix")

    # K02 and K11 are the same second moment by Hermiticity.
    return m0, m1, m2, m2, m3


def moments(
    n: int, scalar_only: bool = False
) -> dict[str, tuple[Fraction, ...]]:
    """Compute exact raw projected moments at g=1 for integer n >= 2.

    vac, phi and J return (K00, K01, K02, K11, K12).
    T returns (K00, K01). With scalar_only=True, only vac is computed.
    No fourth moment or spectral input enters the calculation.
    """
    if isinstance(n, bool) or not isinstance(n, int):
        raise TypeError("n must be an integer")
    if n < 2:
        raise ValueError("n must be at least two")
    if not isinstance(scalar_only, bool):
        raise TypeError("scalar_only must be a boolean")

    vacuum = []
    phi = []
    current = []
    stress = []
    phi_scale = Fraction(4 * (n + 4)**2, 5)

    for k in range(4):
        word = "H" * k
        base, x_base, _ = _project(n, word)
        vacuum.append(base)

        if scalar_only:
            continue

        phi.append(phi_scale * x_base)

        _, x_jx, j_parallel = _project(n, "J" + word + "J")
        current.append((3 * x_jx + j_parallel) / 10)

        if k < 2:
            tensor, _, _ = _project(n, "T" + word + "T")
            stress.append(tensor)

    result = {"vac": _pack(n, vacuum)}
    if not scalar_only:
        result["phi"] = _pack(n, phi)
        result["J"] = _pack(n, current)
        result["T"] = _pack(n, stress)

    return result
