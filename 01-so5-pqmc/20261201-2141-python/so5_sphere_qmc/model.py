"""Hermitian orbital vertices for the LLL contact pseudopotential V0 = 1."""

from functools import lru_cache
from math import sqrt

import numpy as np
from scipy.special import gammaln


def _max_spin_coefficient(n, a, b):
    """Clebsch-Gordan coefficient coupling two LLL orbitals to J = 2s.

    Uses log-gamma so large N (e.g. N=48, 64, 100+) never overflows integer/float ratios.
    """
    log_num = (
        gammaln(n) - gammaln(a + 1) - gammaln(n - a)
        + gammaln(n) - gammaln(b + 1) - gammaln(n - b)
    )
    log_den = gammaln(2 * n - 1) - gammaln(a + b + 1) - gammaln(2 * n - 1 - a - b)
    return float(np.exp(0.5 * (log_num - log_den)))


@lru_cache(maxsize=16)
def orbital_bands(n):
    """Return real factors F for each transfer d. F.T @ F is its contact kernel.

    Row r stores only matrix elements (j+d,j). Paired Hermitian cosine and
    sine combinations reconstruct both orientations of a nonzero transfer.
    The factors need O(n^3) storage and span all n^2 Hermitian density modes.
    At large N (e.g. N >= 32), negative computed eigenvalues within numerical
    noise are clipped to zero; tiny positive eigenvalues below float64 machine
    precision relative to the O(1) leading mode remain subject to eigensolver
    rounding and may lose relative accuracy.
    """
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be a positive integer orbital count")
    cg = np.array([[_max_spin_coefficient(n, a, b) for b in range(n)] for a in range(n)])
    bands = []
    for d in range(n):
        width = n - d
        cross = cg[d:, :width]
        kernel = cross * cross.T
        values, vectors = np.linalg.eigh(kernel)
        if values[0] < -32 * np.finfo(float).eps * n * values[-1]:
            raise ArithmeticError("contact kernel is not positive semidefinite")
        factor = np.sqrt(np.maximum(values, 0.0))[:, None] * vectors.T
        factor.setflags(write=False)
        bands.append(factor)
    return tuple(bands)


@lru_cache(maxsize=4)
def density_vertices(n):
    """Materialize the n^2 vertices for the dense small-N reference backend."""
    if n ** 4 * np.dtype(complex).itemsize > 256 * 1024 ** 2:
        raise ValueError("dense vertex reference exceeds 256 MiB; use orbital_bands")
    matrices = []
    for d, factor in enumerate(orbital_bands(n)):
        j = np.arange(n - d)
        for row in factor:
            band = np.zeros((n, n), dtype=complex)
            band[j + d, j] = row
            if d == 0:
                matrices.append(band)
            else:
                matrices.append((band + band.T) / sqrt(2))
                matrices.append(1j * (band - band.T) / sqrt(2))
    result = np.stack(matrices)
    result.setflags(write=False)
    return result
