"""Post-seal spectrum replay with no archive or project imports.

The caller authenticates and joins the raw high/low fields. Only the original
prefix is archived. The complete transformed spectrum is independently checked.
"""
from decimal import Decimal as D, localcontext, ROUND_HALF_EVEN
import math
import warnings
import numpy as np


def _need(ok):
    if not ok:
        raise ArithmeticError


def _numbers(values, size):
    _need(type(values) is list and len(values) == size)
    _need(all(type(x) in (float, int) and math.isfinite(x) for x in values))
    return np.asarray(values, dtype=np.float64)


def _decimal(a):
    return np.array([D.from_float(float(x)) for x in a.flat],
                    dtype=object).reshape(a.shape)


def _sym(a):
    return (a + a.T) / 2


def _real(a):
    x = np.asarray(a, dtype=np.float64)
    _need(np.isfinite(x).all())
    return _sym(x)


def _tol(x):
    return 1.e-6 * np.maximum(1., np.abs(x))


def _match(x, y):
    _need(x.shape == y.shape and np.isfinite(x).all() and np.isfinite(y).all())
    _need(np.all(np.abs(x - y) <= _tol(y)))


def _matrix(raw, name, width, m):
    a = np.asarray(raw[name], dtype=object)
    _need(a.shape == (width * width,))
    x = a.reshape(width, width)[:m, :m]
    _need(all(type(v) is D and v.is_finite() for v in x.flat))
    _need(max(abs(x - x.T).flat) <= D("1e-9") * max(1, max(abs(x).flat)))
    return _sym(x)


def _metric_entry(x):
    # Reproduce the 64-significand-bit symmetric average before binary64
    # projector selection. Keep the unrounded Decimal matrix for contractions.
    if not x:
        return 0.
    unit = D(2) ** (math.frexp(float(x))[1] - 64)
    if abs(x) < unit * (1 << 63):
        unit /= 2
    return float(round(x / unit) * unit)


def _frame(g, step, cut):
    m = len(g)
    gd = np.array([_metric_entry(x) for x in g.flat]).reshape(m, m)
    lam, v = np.linalg.eigh(gd)
    other = np.linalg.eigvalsh(_real(g), UPLO="U")
    saved = _numbers(step["metric"], m)
    _need(lam[-1] > 0 and lam[0] > -1.e-10 * max(1., lam[-1]))
    bound = cut * lam[-1]
    keep = lam > bound
    rank = int(np.count_nonzero(keep))
    _need(type(step["rank"]) is int and step["rank"] == rank > 0)
    edge = np.min(abs(lam - bound)) <= .01 * bound
    _need(edge == ("METRIC_EDGE" in step["flags"]))
    for a in (other, saved):
        _need(np.all(np.diff(a) >= 0))
        _need(np.max(abs(a - lam)) <= 64 * m * np.finfo(float).eps * lam[-1])
        _need(np.array_equal(a > cut * a[-1], keep))
        _need((np.min(abs(a - cut * a[-1])) <= .01 * cut * a[-1]) == edge)

    # Scaling only preconditions the retained pencil. Its actual metric
    # is contracted again in Decimal and never treated as exactly identity.
    basis = v[:, keep]
    y = _decimal(basis / np.sqrt(lam[keep]))
    gram = _sym(y.T @ (g @ y))
    _need(np.max(abs(_real(gram) - np.eye(rank))) < 2.e-6)
    return y, gram, basis


def _pencil(a, mass):
    # Spectral congruence for a positive definite, preconditioned metric.
    # No rank truncation or explicit matrix inverse at this stage.
    s = _real(mass)
    h = _real(a)
    d, q = np.linalg.eigh(s, UPLO="U")
    _need(np.isfinite(d).all() and d[0] > 0)
    w = q / np.sqrt(d)
    reduced = _sym(w.T @ h @ w)
    e, r = np.linalg.eigh(reduced, UPLO="U")
    c = w @ r
    _need(np.isfinite(e).all() and np.all(np.diff(e) >= 0))
    _need(np.max(abs(c.T @ s @ c - np.eye(len(e)))) <= 1.e-10)
    _need(np.all(np.linalg.norm(h @ c - (s @ c) * e, axis=0)
                 <= 1.e-10 * max(1., np.linalg.norm(h)) *
                 np.maximum(1., np.linalg.norm(c, axis=0))))
    return e, c


def _coefficients(roots, m):
    cols = []
    for root in roots:
        hi = _numbers(root["coefficients"], m)
        lo = _numbers(root["low"], m)
        c = _decimal(hi) + _decimal(lo)
        _need(np.array_equal(c.astype(float), hi))
        cols.append(c)
    return np.column_stack(cols)


def _cluster(en, alternate, old, modes, g, x, q, contact):
    flags = contact["flags"]
    close = np.diff(en) <= 1.e-8
    _need(np.array_equal(close, np.diff(alternate) <= 1.e-8))
    missing = len(en) == 1
    vacuum = bool(not missing and close[0])
    _need(missing == ("NO_S" in flags))
    _need(vacuum == ("VACUUM_CLUSTER" in flags))
    if not missing:
        _need(vacuum == (old[1] - old[0] <= 1.e-8))

    count = 0
    total = None
    if not missing and not vacuum:
        stop = 2
        while stop < len(en) and close[stop - 1]:
            stop += 1
        count = stop - 1

        # Reconstruct the vacuum and the entire contiguous excited projector.
        # No archived eigenvector or contact value enters this calculation.
        u = modes[:, 0]
        mass = u @ (g @ u)
        _need(mass > 0)
        u = u / mass.sqrt()
        gu, xu = g @ u, x @ u
        mean = u @ xu
        square = u @ (q @ u) - mean * mean
        good = square >= 0 and square.sqrt() > D.from_float(1.e-12)
        _need((square < 0) == ("NEGATIVE_CONNECTED" in flags))
        _need(good == ("NO_NORM" not in flags))
        if good:
            signal = xu - gu * mean
            group = modes[:, 1:stop]
            amplitudes = group.T @ signal
            # Correct residual loss of orthonormality inside the cluster.
            metric = _real(group.T @ (g @ group))
            _need(np.max(abs(metric - np.eye(count))) <= 1.e-8)
            p = np.asarray(amplitudes / square.sqrt(), dtype=float)
            t = np.linalg.solve(np.linalg.cholesky(metric), p)
            total = float(t @ t)
            _need(math.isfinite(total) and total >= 0)

    _need(type(contact["multiplicity"]) is int and contact["multiplicity"] == count)
    _need((count > 1) == ("S_CLUSTER" in flags))
    saved = contact["cluster_weight"]
    if total is None:
        _need(saved is None)
    else:
        _need(type(saved) is float and math.isfinite(saved) and saved >= 0)
        _need(abs(saved - total) <= 1.e-6 * max(1., abs(total)))
    return vacuum, count, total


def _sector(n, key, i, cut, step, row, raw):
    width = 8 * ((n - 1) // 2 if key == "S" else 1)
    m = width * (i + 1) // 8
    _need(len(raw["lengths"]) == width and 0 < m <= 40)
    _need(step["depth"] == i + 1 and step["cut"] == cut)
    g, b, k = (_matrix(raw, t, width, m) for t in "GBK")
    y, mass, basis = _frame(g, step, cut)
    rank = y.shape[1]
    wanted = 2 if key == "S" else 1
    count = min(rank, wanted)
    roots = step["roots"]
    _need(len(roots) == count)
    _need((rank < wanted) == ("MISSING" in step["flags"]))

    # Three cubic Decimal contractions retain cancellation-sensitive terms.
    h = _sym(y.T @ (b @ y))
    second = _sym(y.T @ (k @ y))
    u = 2 * n - 1
    high = 6 * u
    en, rotation = _pencil(h + mass * u, mass)
    modes = y @ _decimal(rotation)
    old = _numbers([r["energy"] for r in roots], count)
    _match(old, en[:count])

    # Validate archived vectors through invariant subspace membership and
    # projected residuals, allowing rotations within a degenerate eigenspace.
    c = _coefficients(roots, m)
    cf = c.astype(float)
    _need(np.all(np.linalg.norm(cf - basis @ (basis.T @ cf), axis=0)
                 <= 1.e-6 * np.linalg.norm(cf, axis=0)))
    overlap = np.asarray(modes.T @ (g @ c), dtype=float)
    _need(np.max(abs(overlap.T @ overlap - np.eye(count))) <= 1.e-6)
    _need(np.all(np.linalg.norm((en[:, None] - old) * overlap, axis=0)
                 <= _tol(old)))

    denominator = mass * high - h
    numerator = h * high - second + denominator * u
    transformed, _ = _pencil(numerator, denominator)

    # Independent identity in the original energy eigenbasis.
    shifts = en - u
    scale = high - shifts
    _need(np.all(scale > 0))
    krot = _sym(rotation.T @ _real(second) @ rotation)
    loss = krot - np.diag(shifts * shifts)
    corrected = np.diag(en) - loss / np.sqrt(np.outer(scale, scale))
    alternate = np.linalg.eigvalsh(_sym(corrected))
    _match(alternate, transformed)

    full = _numbers(row["all_energies"][key], rank)
    prefix = _numbers(row["energies"][key], count)
    _need(np.all(np.diff(full) >= 0))
    _need(prefix.tobytes() == full[:count].tobytes())
    _match(full, transformed)
    _match(full, alternate)
    for spectrum in (full, transformed, alternate):
        _need(np.all(spectrum <= en + _tol(en)))
    _need(np.all(prefix <= old + _tol(old)))

    if key == "S":
        # Check cluster boundaries again using a shifted, Cholesky-reduced
        # original pencil and the opposite LAPACK triangle.
        l = np.linalg.cholesky(_real(mass))
        a = np.linalg.solve(l, _real(h))
        a = np.linalg.solve(l, a.T)
        independent = np.linalg.eigvalsh(_sym(a), UPLO="L") + u
        _match(independent, en)
        x, q = (_matrix(raw, t, width, m) for t in ("X", "Q"))
        return _cluster(en, independent, old, modes, g, x, q, row["contact"])


def replay(n, trial, i, row, data) -> tuple[bool, int, float | None]:
    """Raise without exposing numerical diagnostics on any disagreement."""
    with localcontext() as ctx, warnings.catch_warnings(), np.errstate(
            divide="raise", invalid="raise", over="raise"):
        ctx.prec = 192
        ctx.rounding = ROUND_HALF_EVEN
        warnings.simplefilter("error")
        _need(type(n) is int and 3 <= n <= 12)
        _need(type(i) is int and 0 <= i < 8)
        cut = trial["cut"]
        _need(cut in (1.e-8, 1.e-7, 1.e-9))
        _need((row["n"], row["depth"], row["cut"]) == (n, i + 1, cut))
        channels = trial["channels"]
        for mapping in (channels, data, row["energies"], row["all_energies"]):
            _need(set(mapping) == set("SJT"))
        for key in "SJT":
            _need(len(channels[key]) == 8)
            result = _sector(n, key, i, cut, channels[key][i], row, data[key])
            if key == "S":
                scalar = result
        return scalar
