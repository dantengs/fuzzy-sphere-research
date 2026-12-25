"""Independent verification of one paired-sector Ritz result."""
import numpy as np
from scipy.linalg import eigh, eigvalsh

R = np.longdouble
TOL = R("2e-6")


def _check(condition, label):
    if not np.all(condition):
        raise ArithmeticError("Ritz verification failed: " + label)


def _array(value, shape):
    a = np.asarray(value)
    _check(a.shape == shape and a.dtype.kind == "f", "array schema")
    _check(np.isfinite(a), "nonfinite array")
    return a.astype(R, copy=False)


def _metric(d, cut):
    _check(d[0] >= -1.e-10 * max(1., d[-1]), "indefinite metric")
    if d[-1] <= 0:
        return 0, ["ZERO_METRIC"]
    bound = cut * d[-1]
    edge = np.min(np.abs(d - bound)) <= .01 * bound
    return int(np.count_nonzero(d > bound)), ["METRIC_EDGE"] if edge else []


def _close(actual, expected, label):
    _check(np.isfinite(expected), label)
    _check(np.abs(actual - expected) <= TOL * np.maximum(1, np.abs(expected)),
           label)


@np.errstate(over="raise", invalid="raise", divide="raise")
def verify(g, h, n, k, cut, item):
    """Raise on inconsistency. Never modify inputs or the reported result."""
    g, h = np.asarray(g), np.asarray(h)
    _check(g.ndim == 2 and g.shape[0] > 0, "metric dimensions")
    m = g.shape[0]
    _check(g.shape == h.shape == (m, m), "matrix dimensions")
    _check(g.dtype == h.dtype == np.dtype(R), "input precision")
    _check(np.isfinite(g).all() and np.isfinite(h).all(), "input finiteness")
    _check(k in ("S", "J") and 0 < cut < 1, "sector or cutoff")
    _check(isinstance(n, (int, np.integer)) and n > 0, "size")
    _check(np.max(np.abs(g - g.T)) < 1.e-10, "metric symmetry")

    G = (g + g.T) / R(2)
    H = (h + h.T) / R(2)
    d, q = eigh(G.astype(np.float64), lower=False, driver="ev")
    _check(np.isfinite(d).all() and np.isfinite(q).all(), "metric solve")
    rank, flags = _metric(d, cut)

    # Validate the reported metric decomposition used by diagnostics.
    a = _array(item["eig"], (m,))
    v = _array(item["v"], (m, m))
    eps = R(64 * m) * np.finfo(np.float64).eps
    scale = np.max(np.abs(d.astype(R)))
    _check(np.diff(a) >= 0, "metric ordering")
    _check(np.abs(a - d) <= eps * scale, "metric eigenvalues")
    _check(np.abs(v.T @ v - np.eye(m)) <= eps, "metric orthogonality")
    _check(np.abs(G @ v - v * a) <= eps * scale, "metric eigenvectors")
    _check(_metric(a.astype(np.float64), cut) == (rank, flags),
           "metric classification")
    _check(type(item["rank"]) is int and item["rank"] == rank, "rank")

    take = min(rank, 3 if k == "S" else 2)
    energy = _array(item["energy"], (take,))
    if rank == 0:
        _check("c" not in item and item["flags"] == flags, "zero metric")
        return

    # Independent retained coordinates, without production whitening.
    Q = q[:, -rank:].astype(R)
    c = _array(item["c"], (m, take))
    outside = c - Q @ (Q.T @ c)
    _check(np.sum(outside**2, axis=0) <= TOL**2 * np.sum(c**2, axis=0),
           "retained subspace")

    def compress(x):
        y = Q.T @ (x @ Q)
        return ((y + y.T) / R(2)).astype(np.float64)

    roots = eigvalsh(compress(H), compress(G), lower=False, type=1,
                     driver="gvx", subset_by_index=(0, take - 1))
    _check(roots.shape == (take,), "root count")
    shift = R(2 * int(n) - 1)
    reference = roots.astype(R) + shift
    _check(np.diff(energy) >= 0, "energy ordering")
    _close(energy, reference, "lowest generalized roots")

    gc, hc = G @ c, H @ c
    gram = c.T @ gc
    _check(np.abs(gram - np.eye(take)) <= TOL, "G orthonormality")
    rayleigh = np.sum(c * hc, axis=0) / np.diag(gram)
    _close(energy, rayleigh + shift, "Rayleigh energies")

    lam = energy - shift
    residual = Q.T @ (hc - gc * lam)
    weights = np.sqrt(d[-rank:].astype(R))[:, None]
    _check(np.abs(residual) <= TOL * weights * np.maximum(1, np.abs(lam)),
           "projected stationarity")

    negative = energy[0] < -1.e-7
    _check(negative == (reference[0] < -1.e-7), "negative threshold")
    if negative:
        flags.append("NEGATIVE_ENERGY")
    _check(item["flags"] == flags, "reported flags")
