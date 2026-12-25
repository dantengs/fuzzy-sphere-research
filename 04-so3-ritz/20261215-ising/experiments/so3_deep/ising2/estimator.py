"""Blind Ising v2 MC estimator. Unexecuted and untested on scientific data.
Branch confirmation supplied by dispatcher. Set BLAS variables before startup
if the host process imports NumPy or SciPy before importing this module.
"""

import os

os.environ.update(
    OPENBLAS_CORETYPE="Haswell",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)

import numpy as np
from scipy.linalg import eigh


def estimate(blocks):
    """Return full-sample estimates and paired delete-one-block statistics."""
    matrices = []
    for d in range(2):
        for c, width in enumerate((3, 2, 2)):
            x = blocks[f"b{d}{c}"]
            if (
                not isinstance(x, np.ndarray)
                or x.dtype != np.float64
                or x.shape != (256, 3, width, width)
            ):
                raise ValueError("Invalid measurement block format")
            if not np.isfinite(x).all():
                raise FloatingPointError("Nonfinite measurement block")
            if not np.array_equal(x, x.swapaxes(-1, -2)):
                raise ValueError("Asymmetric measurement block")
            matrices.append(x)

    result = {}
    with np.errstate(divide="raise", invalid="raise", over="raise"):
        for name, start, stop in (
            ("pool", 0, 256),
            ("first", 0, 128),
            ("second", 128, 256),
        ):
            m = stop - start
            samples = [x[start:stop] for x in matrices]
            totals = [x.sum(axis=0, dtype=np.float64) for x in samples]
            estimates = np.empty((m + 1, 18), dtype=np.float64)

            # Row zero uses all blocks. Row j+1 deletes block j jointly
            # across both streams, all sectors and both depths.
            for j in range(-1, m):
                for d in range(2):
                    roots = []
                    for c in range(3):
                        k = 3 * d + c
                        if j == -1:
                            mean = totals[k] / m
                        else:
                            mean = (totals[k] - samples[k][j]) / (m - 1)

                        g, a, v = mean
                        h = a + v
                        if not np.isfinite(mean).all() or not np.isfinite(h).all():
                            raise FloatingPointError("Nonfinite mean matrix")

                        metric = eigh(g, eigvals_only=True, driver="evd")
                        if (
                            not np.isfinite(metric).all()
                            or metric[0] <= 0.0
                            or metric[0] / metric[-1] <= 1.0e-10
                        ):
                            raise np.linalg.LinAlgError("Invalid trial metric")

                        energies = eigh(
                            h, g, type=1, eigvals_only=True, driver="gvd"
                        )
                        if not np.isfinite(energies).all():
                            raise FloatingPointError("Nonfinite generalized roots")
                        roots.append(energies)

                    e0, epsilon = roots[0][:2]
                    sigma = roots[1][0]
                    tensor = roots[2][0]
                    gs = sigma - e0
                    ge = epsilon - e0
                    gt = tensor - e0
                    if min(gs, ge, gt) <= 0.0:
                        raise ValueError("Nonpositive excitation gap")

                    estimates[j + 1, 9 * d:9 * (d + 1)] = (
                        e0, sigma, epsilon, tensor,
                        gs, ge, gt, 3.0 * gs / gt, 3.0 * ge / gt,
                    )

            if not np.isfinite(estimates).all():
                raise FloatingPointError("Nonfinite spectral coordinate")

            value = estimates[0]
            deleted = estimates[1:]

            # Center differences first to retain small jackknife variations.
            shifts = deleted - value
            mean_shift = shifts.mean(axis=0, dtype=np.float64)
            bias = (m - 1) * mean_shift
            centered = shifts - mean_shift
            covariance = ((m - 1) / m) * (centered.T @ centered)
            variance = np.diag(covariance)
            if (
                not np.isfinite(covariance).all()
                or not np.isfinite(bias).all()
                or np.any(variance < 0.0)
            ):
                raise FloatingPointError("Invalid jackknife statistics")
            se = np.sqrt(variance)

            result[name] = dict(
                value=value.tolist(),
                se=se.tolist(),
                bias=bias.tolist(),
                covariance=covariance.tolist(),
                deleted=deleted.tolist(),
            )

    return result
