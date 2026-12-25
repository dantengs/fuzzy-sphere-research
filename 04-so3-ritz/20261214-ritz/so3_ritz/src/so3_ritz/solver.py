"""Exact moment reduction for the SO(3) depth-one and depth-two Ritz problem.

For C = H/U - I, orthogonalize Cv against v. The resulting normalized
Hamiltonian has diagonal entries h00, h11 and squared off-diagonal
entry Var_v(H). Its center and squared root separation are rational.

All rank decisions and algebraic invariants use exact arithmetic.
Only the final evaluation of radicals uses decimal arithmetic.
"""

from collections.abc import Mapping, Sequence
from decimal import (
    MAX_EMAX,
    MIN_EMIN,
    ROUND_HALF_EVEN,
    Context,
    Decimal,
    DivisionByZero,
    InvalidOperation,
    Overflow,
    Underflow,
)
from fractions import Fraction
from typing import NamedTuple, Optional

from .wick import moments
from .singlet import scalar_moments


_CHANNELS = ("vac", "phi", "J", "T")
_CUTOFF = Fraction(1, 10**9)
_RHO2_LIMIT = ((1 - _CUTOFF) / (1 + _CUTOFF)) ** 2


class _Roots(NamedTuple):
    """Exact representation of center +/- sqrt(radius2).

    A single root has zero radius. Every accepted depth-two pencil
    has strictly positive radius because its variance is positive.
    """

    center: Fraction
    radius2: Fraction = Fraction(0)


def _check_n(n: int) -> None:
    if type(n) is not int:
        raise TypeError("n must be an integer")
    if n < 2:
        raise ValueError("n must be at least two")


def _seed_norms(n: int) -> dict[str, Fraction]:
    """Raw projected norms, with bare orbital magnetic quantum numbers."""
    z = Fraction(6, (n + 2) * (n + 3))
    sum_m2 = Fraction(n * (n * n - 1), 12)
    return {
        "vac": z,
        "phi": z * Fraction(4 * n * (n + 4), 5),
        "J": z * Fraction(4 * n, 5 * (n + 1)) * sum_m2,
    }


def _rational(x: Fraction) -> str:
    """Render a reduced fraction without rounding large integers."""
    numerator = format(Decimal(x.numerator), "f")
    if x.denominator == 1:
        return numerator
    return numerator + "/" + format(Decimal(x.denominator), "f")


def _depth_two(
    unit: int,
    row: tuple[Fraction, ...],
) -> tuple[int, Optional[_Roots], Fraction]:
    """Return retained rank, complete root pair if available, and variance."""
    m0, m1, m2, k11, m3 = row

    # The Wick implementation may reuse the same exact second moment.
    # This checks the interface identity, not independent contractions.
    if k11 != m2:
        raise ValueError("K11 and K02 disagree")

    mu = m1 / m0
    residual = m2 - mu * m1

    # With m0 positive, this Schur complement certifies Gram PSD.
    if residual < 0:
        raise ValueError("indefinite projected Gram matrix")

    if residual == 0 and m0*m3 != m1*m2:
        raise ValueError("inconsistent singular Krylov moments")
    # At the chosen coupling H/U = I + C is positive semidefinite.
    h00, h01, h11 = m0 + m1, m1 + m2, m2 + m3
    if h00 < 0 or h11 < 0 or h00*h11 < h01**2:
        raise ValueError("indefinite Hamiltonian form")
    variance = unit**2 * residual / m0

    # The frozen convention requires every diagonal entry to be positive.
    if m2 == 0:
        return 0, None, variance

    # The diagonally normalized metric has eigenvalues 1 +/- |rho|,
    # where rho^2 = m1^2 / (m0*m2). The smaller eigenvalue survives
    # precisely when rho^2 < ((1-cutoff)/(1+cutoff))^2.
    if m1**2 >= _RHO2_LIMIT * m0 * m2:
        return 1, None, variance

    # Orthogonal basis vectors before normalization are v and (C-mu)v.
    # Their squared norms are m0 and residual, respectively.
    beta = (m3 - 2 * mu * m2 + mu**2 * m1) / residual
    h00 = unit * (1 + mu)
    h11 = unit * (1 + beta)

    center = (h00 + h11) / 2
    radius2 = ((h00 - h11) / 2) ** 2 + variance
    return 2, _Roots(center, radius2), variance


def _render(levels: dict[str, Optional[_Roots]]) -> tuple[dict, dict]:
    """Evaluate radicals using a private context and stable identities."""
    ctx = Context(
        prec=90,
        rounding=ROUND_HALF_EVEN,
        Emin=MIN_EMIN,
        Emax=MAX_EMAX,
        capitals=1,
        clamp=0,
        flags=[],
        traps=[InvalidOperation, DivisionByZero, Overflow, Underflow],
    )

    def dec(x: Fraction) -> Decimal:
        return ctx.divide(Decimal(x.numerator), Decimal(x.denominator))

    def sqrt_q(x: Fraction) -> Decimal:
        return ctx.sqrt(dec(x))

    def text(x: Decimal) -> str:
        if not x.is_finite():
            raise ArithmeticError("nonfinite Ritz quantity")
        return "0" if x.is_zero() else ctx.to_sci_string(x)

    def plus_radical(a: Fraction, b: Fraction) -> Decimal:
        """Evaluate a + sqrt(b), rationalizing any cancellation."""
        if b == 0:
            return dec(a)

        radical = sqrt_q(b)
        if a >= 0:
            return ctx.add(dec(a), radical)

        # The numerator is evaluated exactly, including exact zero.
        return ctx.divide(dec(b - a**2), ctx.add(radical, dec(-a)))

    def lower_difference(source: _Roots, vacuum: _Roots) -> Decimal:
        """Evaluate the difference of lowest roots without rounded subtraction."""
        a = source.center - vacuum.center
        b = vacuum.radius2
        c = source.radius2

        # Desired difference is a + sqrt(b) - sqrt(c).
        if b == c:
            return dec(a)

        # Arrange for a nonnegative rational part before conjugation.
        negate = a < 0
        if negate:
            a, b, c = -a, c, b

        # Multiply by a + sqrt(b) + sqrt(c). The numerator becomes
        # (a^2 + b - c) + sqrt(4*a^2*b), evaluated stably above.
        # Since b != c, the denominator is strictly positive.
        numerator = plus_radical(a**2 + b - c, 4 * a**2 * b)
        denominator = ctx.add(plus_radical(a, b), sqrt_q(c))
        value = ctx.divide(numerator, denominator)
        return ctx.minus(value) if negate else value

    roots = {}
    for key, level in levels.items():
        if level is None:
            roots[key] = []
        elif level.radius2 == 0:
            roots[key] = [text(dec(level.center))]
        else:
            center, radius2 = level
            lower = ctx.minus(plus_radical(-center, radius2))
            upper = plus_radical(center, radius2)
            roots[key] = [text(lower), text(upper)]

    pair = levels["vac2"]
    offsets = {
        "S2": text(sqrt_q(4 * pair.radius2)) if pair is not None else None
    }

    for key in ("J1", "J2", "phi1", "phi2", "T1"):
        if key not in levels:
            continue
        source = levels[key]
        vacuum = levels["vac" + key[-1]]
        offsets[key] = (
            text(lower_difference(source, vacuum))
            if source is not None and vacuum is not None
            else None
        )

    return roots, offsets


def reduce_moments(
    n: int,
    data: Mapping[str, Sequence[Fraction]],
) -> dict:
    """Validate and reduce exact raw moments independently of their producer.

    Accept either the complete channel set or the vacuum alone.
    Missing requested roots remain empty, with dependent offsets null.
    """
    _check_n(n)

    if not isinstance(data, Mapping):
        raise TypeError("moment data must be a mapping")

    channels = ("vac",) if set(data) == {"vac"} else _CHANNELS
    if set(data) != set(channels):
        raise ValueError("invalid moment channel set")

    unit = 2 * n - 1
    norms = _seed_norms(n)
    raw = {}
    ranks = {}
    levels: dict[str, Optional[_Roots]] = {}
    scalar = {}

    for name in channels:
        values = data[name]
        if not isinstance(values, Sequence):
            raise TypeError("moment row must be a sequence")

        row = tuple(values)
        expected_length = 2 if name == "T" else 5
        if len(row) != expected_length:
            raise ValueError("invalid moment row length")
        if any(type(x) is not Fraction for x in row):
            raise TypeError("all moments must be exact Fraction instances")

        m0, m1 = row[:2]
        if name == "T":
            if m0 < 0:
                raise ValueError("negative T norm")
            if m0 + m1 < 0:
                raise ValueError("negative T Hamiltonian form")
            if m0 == 0 and m1 != 0:
                raise ValueError("nonzero insertion for a null T seed")
        elif m0 != norms[name]:
            raise ValueError("incorrect raw seed norm for " + name)

        raw[name] = [_rational(x) for x in row]

        key = name + "1"
        ranks[key] = int(m0 > 0)
        levels[key] = _Roots(unit * (1 + m1 / m0)) if m0 > 0 else None

        if name == "T":
            continue

        key = name + "2"
        rank, pair, variance = _depth_two(unit, row)
        ranks[key] = rank
        levels[key] = pair

        if name == "vac":
            # The original normalized seed variance exists independently
            # of whether the depth-two rank passes the reporting cutoff.
            scalar = {
                "variance_H": _rational(variance),
                "gap_squared": (
                    _rational(4 * pair.radius2) if pair is not None else None
                ),
                "center_H": (
                    _rational(pair.center) if pair is not None else None
                ),
            }

    roots, offsets = _render(levels)
    return {
        "n": n,
        "moments": raw,
        "ranks": ranks,
        "roots": roots,
        "offsets": offsets,
        "scalar": scalar,
    }


def solve(n: int, *, scalar_only: bool = False) -> dict:
    """Compute exact projected moments and return one JSON-serializable point."""
    _check_n(n)
    if type(scalar_only) is not bool:
        raise TypeError("scalar_only must be a boolean")

    data = {"vac": scalar_moments(n)} if scalar_only else moments(n)
    expected = {"vac"} if scalar_only else set(_CHANNELS)
    if not isinstance(data, Mapping) or set(data) != expected:
        raise ValueError("unexpected channels from the moment producer")

    return reduce_moments(n, data)
