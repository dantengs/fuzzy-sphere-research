"""check_diagnostics.py — independent replay of paired diagnostics.

Static source review only. Branch verification relies on the dispatcher.
No tests, calculations, or physical data inspection were performed.
Assumes check_draw validates the raw measurements and replay_row supplies
the corresponding observation slices and fixed metrics.
"""
import math
import numpy as np
import verify_ritz
from check_joint import need, match

R = np.longdouble
F = np.float64
EPS = np.finfo(R).eps


def _floats(value, shape):
    a = np.asarray(value, dtype=object)
    need(type(value) is list and a.shape == shape)
    need(all(type(x) is float and math.isfinite(x) for x in a.flat))
    return a.astype(F)


def _unpack(z):
    need(z.dtype == F and z.shape[0] == 2 and np.isfinite(z).all())
    hi = z[0].astype(R)
    x = hi + z[1]
    need(np.isfinite(x).all())
    need(np.array_equal(x.astype(F), z[0]))
    need(np.array_equal(x - hi, z[1]))
    return x


def _axes(g, h, n, k, cut, data):
    d = len(g)
    rank = data.pop("rank")
    need(type(rank) is int and 0 <= rank <= d)
    take = min(rank, 3 if k == "S" else 2)
    a = _floats(data.pop("metric"), (d,))
    v = _floats(data.pop("frame"), (d, d))
    e = _floats(data.pop("energy"), (take,)).tolist()
    packed = data.pop("coeff")

    flags = []
    if a[-1] <= 0:
        need(rank == 0)
        flags.append("ZERO_METRIC")
    else:
        bound = cut * a[-1]
        need(rank == np.count_nonzero(a > bound))
        if np.any(abs(a - bound) <= .01 * bound):
            flags.append("METRIC_EDGE")
        if e[0] < -1.e-7:
            flags.append("NEGATIVE_ENERGY")

    item = dict(rank=rank, eig=a, v=v, energy=e, flags=flags)
    if rank:
        item["c"] = _unpack(_floats(packed, (2, d, take)))
    else:
        need(packed is None)

    verify_ritz.verify(g, h, n, k, cut, item)
    return rank, a, v.astype(R), e, item.get("c")


def _project(x, u):
    # Preserve the archived contraction order, including nonsymmetric B.
    return (x @ u) @ u


def _se(x):
    m = len(x)
    centered = x - np.add.reduce(x, dtype=R) / m
    return float(np.sqrt(np.add.reduce(centered**2, dtype=R) / (m * (m-1))))


def _summary(x):
    need(x.ndim == 1 and np.isfinite(x).all())
    m = len(x)
    mass = np.add.reduce(abs(x), dtype=R)
    if mass == 0:
        return dict(mean=0., se=0., sign=None, eff=None, maximum=None)

    # Normalize before forming the participation ratio. Signed reductions
    # receive an absolute allowance proportional to their L1 scale.
    w = x / mass
    pad = 4 * m * EPS
    return dict(
        mean=(float(np.add.reduce(x, dtype=R) / m), pad * mass / m),
        se=_se(x),
        sign=(float(np.add.reduce(w, dtype=R)), pad),
        eff=float(1 / np.add.reduce(w*w, dtype=R)),
        maximum=float(np.max(abs(w))),
    )


def _asymmetry(b):
    m = len(b)
    skew = b - b.swapaxes(-1, -2)
    mu = np.add.reduce(skew, axis=0, dtype=R) / m
    ss = np.add.reduce((skew - mu)**2, axis=0, dtype=R)
    err = np.sqrt(ss / (m-1)) / np.sqrt(m)
    guard = 1.e-12 * max(1., float(np.max(abs(b))))
    return dict(antisymmetry=float(np.max(abs(mu))),
                asymmetry_z=float(np.max(abs(mu) / (err + guard))))


def _channel(n, raw, x, fixed, k, mode, cut, batch, archived, flags):
    need(type(archived) is dict)
    data = archived.copy()
    m, _, d, _ = x.shape
    need(m > 1 and d > 0 and x.shape == (m, 2, d, d))
    need(x.dtype == R and np.isfinite(x).all())
    need(fixed.shape == (d, d) and fixed.dtype == R)
    need(np.isfinite(fixed).all())

    joint = mode == "joint"
    g, b = x[:, 0], x[:, 1]
    avg = np.add.reduce(x, axis=0, dtype=R) / m
    metric = avg[0] if joint else fixed
    rank, a, v, energies, c = _axes(metric, avg[1], n, k, cut, data)

    expected = _asymmetry(b)
    if expected["asymmetry_z"] > 8.:
        flags.add(k + "_ASYMMETRY")

    if not rank:
        match(data, expected)
        return rank

    boundary = d - rank
    near = []
    if joint:
        ref = _project(g, v[:, -1]) - a[-1]
    for i in range(max(0, boundary-1), boundary+1):
        delta = float(a[i] - cut*a[-1])
        noise = _se(_project(g, v[:, i]) - a[i] - cut*ref) if joint else 0.
        near.append(dict(index=i, delta=delta, se=noise))
        if abs(delta) <= 3*noise:
            flags.add(k + "_RANK_MARGIN")
    expected["threshold"] = near

    def influence(blocks, j):
        u = c[:, j]
        y = _project(blocks[:, 1], u)
        if joint:
            # Preserve binary64 shift evaluation before longdouble products.
            y = y - (energies[j] - 2*n + 1)*_project(blocks[:, 0], u)
        return y

    vectors = [influence(x, j) for j in range(len(energies))]
    expected["influence"] = [_summary(y) for y in vectors]
    for j in range(1, len(energies)):
        gap = energies[j] - energies[j-1]
        if gap <= 3*_se(vectors[j] - vectors[j-1]) + 1.e-9:
            flags.add(k + "_SEPARATION")

    if joint and batch == "pooled":
        z = raw[k + "_layers"]
        need(z.ndim == 6 and 1 <= z.shape[1] <= 3)
        need(z.shape[2:4] == (m, 2) and z.shape[-1] == z.shape[-2] >= d)
        layers = _unpack(z[..., :d, :d])
        expected["by_stratum"] = [
            [_summary(influence(layer, j)) for j in range(len(energies))]
            for layer in layers
        ]

    # Exact field coverage, including absence of inapplicable diagnostics.
    match(data, expected)
    return rank


def check(n, raw, obs, fixed, mode, cut, batch, stored):
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise",
                         under="ignore"):
            need(np.finfo(R).nmant + 1 >= 64)
            need(type(n) is int and n > 0)
            need(mode in ("joint", "fixed") and 0 < cut < 1)
            need(batch in ("pooled", "first", "second"))
            need(type(stored) is dict)
            need(set(stored) == {"channels", "flags", "available"})
            channels = stored["channels"]
            need(type(channels) is dict)
            need(set(channels) == set(obs) == set(fixed) == {"S", "J"})
            need(len(obs["S"]["values"]) == len(obs["J"]["values"]))

            flags = set()
            ranks = {
                k: _channel(n, raw, obs[k]["values"], fixed[k], k,
                            mode, cut, batch, channels[k], flags)
                for k in ("S", "J")
            }
            match(stored["flags"], sorted(flags))
            need(stored["available"] is (ranks["S"] >= 2 and ranks["J"] >= 1))
            return None
    except Exception:
        pass
    raise ArithmeticError("paired diagnostics verification failed")
