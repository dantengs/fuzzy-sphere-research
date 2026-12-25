"""Independent blind verification of direct and extended Ritz rows."""
import numpy as np
import scipy.linalg as la

R = np.longdouble
ROOT = R("2e-6")
WIDTH = R("2e-5")
SYMMETRY = R("1e-9")


class _Rejected(Exception):
    pass


def _require(condition, reason):
    if not condition:
        raise _Rejected(reason)


def _sym(x):
    return (x + x.T) * R("0.5")


def _norm(x):
    return np.sqrt(np.sum(x * x, axis=0, dtype=R))


def _close(x, y, tol, reason):
    _require(np.shape(x) == np.shape(y), reason)
    _require(np.isfinite(x).all() and np.isfinite(y).all(), reason)
    _require(np.all(abs(x - y) <= tol * (1 + abs(y))), reason)


def _matrix(x, size):
    x = np.asarray(x)
    _require(x.dtype == R and x.shape == (size, size), "matrix schema")
    _require(np.isfinite(x).all(), "nonfinite matrix")
    scale = max(R(1), np.max(abs(x), initial=R(0)))
    _require(np.max(abs(x - x.T), initial=R(0)) <= SYMMETRY * scale,
             "matrix symmetry")
    return _sym(x)


def _eigen(x, metric=None):
    if not x.size:
        return np.empty(0, R), np.empty((0, 0), R)
    h = _sym(x).astype(np.float64)
    s = None if metric is None else _sym(metric).astype(np.float64)
    driver = "evd" if s is None else "gvd"
    d, v = la.eigh(h, s, lower=False, driver=driver, check_finite=True)
    _require(np.isfinite(d).all() and np.isfinite(v).all(),
             "eigensystem")
    return d.astype(R), v.astype(R)


def _basis(g, m, mode, cut, parent_cut):
    w = len(g)
    a = w if mode == "direct" else w - 2 * m
    _require(a >= 0, "augmented dimensions")
    eye = np.eye(w, dtype=R)
    d, v = _eigen(g[:a, :a])
    top = max(R(0), d.max(initial=R(0)))
    _require(d.min(initial=R(0)) >= -SYMMETRY * max(R(1), top),
             "parent metric")
    threshold = cut if mode == "direct" else parent_cut
    keep = d > threshold * top

    # U tracks the same span in ordinary coefficient coordinates.
    u = eye[:, :a] @ v[:, keep]
    q = u / np.sqrt(d[keep])
    added = []
    inside = eye[:, a:a + m]
    outside = eye[:, a + m:]
    blocks = {
        "direct": (), "parent": (),
        "inside": (inside,), "outside": (outside,),
        "total": (inside + outside,) if mode == "total" else (),
        "split": (inside, outside),
    }[mode]

    for z in blocks:
        before, _ = _eigen(z.T @ (g @ z))
        scale = max(R(1), before[-1])
        residual = z.copy()
        if q.shape[1]:
            metric = _sym(q.T @ (g @ q))
            factor = la.cho_factor(metric.astype(float), lower=False)
            for _ in range(2):
                rhs = q.T @ (g @ residual)
                correction = la.cho_solve(factor, rhs.astype(float))
                residual -= q @ correction.astype(R)

        # Contract the residual directly to avoid Schur subtraction.
        d, v = _eigen(residual.T @ (g @ residual))
        keep = d > cut * scale
        added.append(int(np.count_nonzero(keep)))
        if not np.any(keep):
            continue
        directions = v[:, keep]
        extra = (residual @ directions) / np.sqrt(d[keep])
        q = np.column_stack((q, extra))

        # Removing earlier columns does not change the joint span.
        raw = z @ directions
        u = np.column_stack((u, raw / _norm(raw)))

    _require(np.isfinite(q).all(), "retained basis")
    _close(u.T @ u, np.eye(u.shape[1], dtype=R), ROOT,
           "coordinate basis")
    return q, u, added, a


def _numbers(values, count):
    _require(type(values) is list and len(values) == count,
             "numeric field dimensions")
    _require(all(type(x) in (float, int, np.float64) for x in values),
             "numeric field type")
    x = np.asarray(values, dtype=np.float64)
    _require(np.isfinite(x).all(), "nonfinite record")
    _require(all(type(t) is not int or int(f) == t
                 for t, f in zip(values, x)), "binary64 encoding")
    return x.astype(R)


def _coefficients(doc, w, count):
    _require(type(doc) is dict and set(doc) == {"hi", "lo"},
             "coefficient schema")

    def decode(rows):
        _require(type(rows) is list and len(rows) == w,
                 "coefficient dimensions")
        return np.asarray([_numbers(row, count) for row in rows],
                          dtype=R).reshape(w, count)

    hi, lo = decode(doc["hi"]), decode(doc["lo"])
    c = hi + lo
    _require(np.isfinite(c).all(), "coefficient finiteness")
    _require(np.array_equal(c.astype(float), hi)
             and np.array_equal(c - hi, lo), "coefficient split")
    return c


def _variance(c, g, b, k):
    norm = np.sum(c * (g @ c), axis=0, dtype=R)
    _require(np.all(norm > 0), "variance normalization")
    mean = np.sum(c * (b @ c), axis=0, dtype=R) / norm
    second = np.sum(c * (k @ c), axis=0, dtype=R) / norm
    return second - mean * mean


def _verify(g, b, k, n, key, record, mode, cut, parent_cut):
    _require(np.finfo(R).nmant >= 63, "working precision")
    _require(type(n) is int and n > 0 and key in ("S", "J", "T"),
             "channel schema")
    _require(mode in ("direct", "parent", "inside", "outside",
                      "total", "split"), "mode")
    _require((k is not None) == (mode == "direct"), "moment schema")
    cut, parent_cut = R(cut), R(parent_cut)
    _require(np.isfinite([cut, parent_cut]).all()
             and cut >= 0 and parent_cut >= 0, "metric threshold")
    w, m = len(g), 2 if key == "S" else 1
    g, b = _matrix(g, w), _matrix(b, w)
    if k is not None:
        k = _matrix(k, w)

    q, u, added, a = _basis(g, m, mode, cut, parent_cut)
    rank = q.shape[1]
    count = min(rank, m)
    _require(type(record) is dict, "record schema")
    _require(type(record["rank"]) is int and record["rank"] == rank,
             "retained rank")
    got = record["added"]
    _require(type(got) is list and all(type(x) is int for x in got)
             and got == added, "addition ranks")
    flags = record["flags"]
    _require(type(flags) is list and all(type(x) is str for x in flags),
             "flag schema")
    energy = _numbers(record["energy"], count)
    c = _coefficients(record["coeff"], w, count)
    if k is None:
        _require(record["variance"] is None, "unexpected variance")
    else:
        variance = _numbers(record["variance"], count)
    if not count:
        return 0

    metric = q.T @ (g @ q)
    d, rotation = _eigen(q.T @ (b @ q), metric)
    frame = q @ rotation
    _close(frame.T @ (g @ frame), np.eye(rank, dtype=R),
           ROOT, "independent frame")
    gc, bc = g @ c, b @ c
    _close(c.T @ gc, np.eye(count, dtype=R), ROOT, "root frame")

    # Check discarded coordinates, including exact Gram-null directions.
    difference = c - u @ (u.T @ c)
    for block in (slice(0, a), slice(a, a + m), slice(a + m, w)):
        _require(np.all(_norm(difference[block])
                        <= ROOT * (1 + _norm(c[block]))),
                 "coefficient membership")

    overlap = frame.T @ gc
    remainder = c - frame @ overlap
    distance = np.sum(remainder * (g @ remainder), axis=0, dtype=R)
    _require(np.all(abs(distance) <= ROOT ** 2), "metric membership")
    ray = np.sum(c * bc, axis=0) / np.sum(c * gc, axis=0)
    target = d[:count]
    shift = R(2 * n - 1)
    _close(ray, target, ROOT, "lowest roots")
    _close(energy, target + shift, ROOT, "absolute energies")
    _close(energy, ray + shift, ROOT, "recorded Rayleigh values")
    defect = frame.T @ (bc - gc * ray)
    _require(np.all(_norm(defect) <= ROOT * (1 + abs(ray))),
             "projected stationarity")

    if k is not None:
        _close(variance, _variance(c, g, b, k), WIDTH, "signed variance")
        # Align within unresolved eigenvalue clusters, including roots
        # beyond the requested count. Never select roots using K.
        tied = abs(d[:, None] - target) <= ROOT * (1 + abs(target))
        aligned = frame @ np.where(tied, overlap, R(0))
        _close(variance, _variance(aligned, g, b, k), WIDTH,
               "independent variance")
    return int(count)


def verify(g, b, k, n, key, record, mode, cut, parent_cut=1.e-8):
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            return _verify(g, b, k, n, key, record, mode, cut, parent_cut)
    except _Rejected as exc:
        reason = exc.args[0]
    except Exception:
        reason = "invalid record or numerical failure"
    raise ArithmeticError(reason) from None
