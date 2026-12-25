"""Independent coherent-state check. See DERIVATION.md for the reduction."""


def scalar(n):
    """
    Return exact, unnormalized projected moments for any integer n >= 2.

    The output order in both channels is
        (K00, K01, K02, K11, K12).

    K02 and K11 use distinct analytical contractions. Their equality
    follows from Hermiticity and rotation invariance.

    Only one length-n integer sum is needed. There is no determinant
    enumeration, numerical quadrature, diagonalization or fitted input.
    """
    from fractions import Fraction
    from math import factorial, prod
    from operator import index

    n = index(n)
    if n < 2:
        raise ValueError("n must be an integer >= 2")

    U = 2 * n - 1
    a = Fraction(1, n)
    b = Fraction(1, U)

    # t_j = binomial(n-1+j,j). Each division is exact.
    t = 1
    total = 1
    for j in range(1, n):
        t = t * (n - 1 + j) // j
        total += t * t

    tau = Fraction(total, (U * t) ** 2)

    # M_3(y) = y^(n-3) sum_j cubic[j] (1-y)^j.
    cubic = (
        6 * a * b + 2 * b * b - 8 * tau,
        6 * a * b - 6 * a * a - 3 * b - 4 * b * b + 6 * tau,
        6 * a - 4 * a * a,
        Fraction(-1),
    )

    def projected(phi):
        def integral(i, j):
            # 6 Beta(i+2,j+2), using only a short rising product.
            value = Fraction(
                6 * factorial(j + 1),
                prod(range(i + 2, i + j + 4)),
            )
            if phi:
                value *= Fraction(
                    4 * (n + 4) ** 2 * (i - j),
                    5 * (i + j + 4),
                )
            return value

        k00 = integral(n, 0)
        k01 = -integral(n - 1, 1)

        # Contact insertion against the untransferred rotated pole.
        k02 = (
            b * integral(n, 0)
            - 2 * (a - b) * integral(n - 1, 1)
            + (1 - 2 * a + b) * integral(n - 2, 2)
        )

        # Overlap of two independently transferred poles.
        k11 = (
            b * integral(n - 2, 0)
            - 2 * a * integral(n - 2, 1)
            + integral(n - 2, 2)
        )

        k12 = sum(
            (coefficient * integral(n - 3, j)
             for j, coefficient in enumerate(cubic)),
            Fraction(0),
        )

        if k02 != k11:
            raise ArithmeticError("exact insertion identity failed")

        return k00, k01, k02, k11, k12

    return {"vac": projected(False), "phi": projected(True)}


def s_report(n):
    """
    Exact scalar trial-space rank and squared S2 separation.

    Uses only scalar(n)["vac"]. No spectral input or diagonalization.

    Put m_j=<A|C^j|A>, mu=m_1/m_0 and

        V = m_2/m_0 - mu^2.

    The independent algebraic simplification of the vacuum Gram
    determinant, divided by m_0^2, is

        V = (n-1)(n-2)(n+2)(n+3)
            / [n^2 (2n-1) (n+1)^2].

    The diagonal-normalized Gram matrix has off-diagonal magnitude

        rho = |m_1| / sqrt(m_0 m_2).

    The prescribed strict relative rank cutoff epsilon is equivalent
    to rho < (1-epsilon)/(1+epsilon). Squaring this condition permits
    an exact rational comparison.

    In the orthonormalized trial basis proportional to A and
    (C-mu)A, the two diagonal entries differ by central_3/V and
    the off-diagonal entry is sqrt(V), where

        central_3 = m_3/m_0 - 3 mu m_2/m_0 + 2 mu^3.

    Consequently the squared ordered scalar Ritz separation in the
    physical H convention is

        S2_squared = (2n-1)^2 [4V + (central_3/V)^2].

    The additive identity shift cancels from the separation.

    This report checks the fixed two-dimensional trial space only.
    A full-rank trial separation does not identify an exact physical
    excitation. K22 is required for a residual certificate and is
    outside the supplied five-moment derivation.
    """
    from fractions import Fraction
    from operator import index

    n = index(n)
    m0, m1, m2, m11, m3 = scalar(n)["vac"]
    U = 2 * n - 1

    if m0 <= 0 or m2 < 0 or m2 != m11:
        raise ArithmeticError("invalid scalar Gram moments")

    mu = m1 / m0
    variance = m2 / m0 - mu * mu

    expected_variance = Fraction(
        (n - 1) * (n - 2) * (n + 2) * (n + 3),
        n * n * U * (n + 1) ** 2,
    )
    if variance != expected_variance:
        raise ArithmeticError("scalar Gram determinant mismatch")

    epsilon = Fraction(1, 10**9)
    full_rank = (
        variance > 0
        and m2 > 0
        and m1 * m1 * (1 + epsilon) ** 2
        < m0 * m2 * (1 - epsilon) ** 2
    )

    if not full_rank:
        return {
            "status": "MISSING",
            "rank": 1,
            "S2_squared": None,
            "residual_verified": False,
        }

    central_3 = m3 / m0 - 3 * mu * (m2 / m0) + 2 * mu**3
    separation_squared = U**2 * (
        4 * variance + (central_3 / variance) ** 2
    )

    return {
        "status": "TRIAL_ONLY",
        "rank": 2,
        "S2_squared": separation_squared,
        "residual_verified": False,
    }
