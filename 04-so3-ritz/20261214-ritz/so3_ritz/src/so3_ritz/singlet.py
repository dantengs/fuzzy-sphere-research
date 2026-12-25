"""Traceless contact projector calculation for the scalar channel.

This path takes O(n) integer recurrence steps. The bit length grows with n.
It needs neither Wick diagrams nor determinants. See THEORY.md.
"""
from fractions import Fraction as Q
from math import comb


def scalar_moments(n):
    """Return (K00, K01, K02, K11, K12) for the unnormalized orbit average."""
    if type(n) is not int:
        raise TypeError("n must be an integer")
    if n < 2:
        raise ValueError("n must be at least two")
    unit = 2*n - 1
    trace_part = Q(unit, n*(n+1)//2)
    norm = unit * (1 - trace_part)  # trace of (V - trace_part I_sym)^2
    m0 = Q(6, (n+2)*(n+3))
    mu = -Q(2, n+1)
    var = Q(norm, unit**2) * Q((n+2)*(n+3), n*(n+1))
    m2 = m0 * (mu**2 + var)

    if not norm:
        # If the traceless component vanishes, CA=mu A. No second root.
        m3 = m0 * mu**3
    else:
        # B_j / D_j = binom(2L-j,L) / binom(2L,L), L=n-1.
        # Use a common denominator to accumulate the squared matrix elements
        # of W at an orbital coherent state aligned with the pole.
        length = n - 1
        denom = comb(2*length, length)
        scale = 2 * trace_part.denominator
        b = denom
        total = 0
        for j in range(n):
            elem = scale*b - denom*trace_part.numerator*(1 + int(j == 0))
            total += elem**2
            b = b * (length-j) // (2*length-j)
        particle_hole = Q(total, (scale * denom)**2) / norm
        two_holes = (1 - trace_part)**2 / norm
        diagonal = Q(6, n) + 2*two_holes - 8*particle_hole
        transfer = 1 - Q(4, n) + 2*two_holes + 2*particle_hole
        nu = diagonal - Q(2, n-1)*transfer
        m3 = m0 * (mu**3 + var * (2*mu + nu))
    return m0, m0*mu, m2, m2, m3
