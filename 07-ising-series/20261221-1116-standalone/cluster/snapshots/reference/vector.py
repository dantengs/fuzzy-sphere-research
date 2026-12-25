"""vector-v1: blind three-state vector-sector Poisson projector."""
import math
import sys
import warnings
from itertools import combinations
from pathlib import Path

import numpy as np

import boundary
import series


HFIELD, V0, V1 = series.HFIELD, series.V0, series.V1
positive = boundary.positive
encode = series.encode
propagate = series.propagate

STAGES = {
    "pilot":  (401, 0.5, 0.025, 64, 512),
    "warm":   (402, 0.5, 0.025, 128, 512),
    "middle": (403, 1.0, 0.025, 128, 512),
    "long":   (404, 2.0, 0.025, 128, 512),
    "fine":   (405, 2.0, 0.0125, 128, 512),
}
GROUPS = ((0,), (1, 2))


def checked(x):
    """Allow exact zero and signed normal binary64 scalars."""
    x = float(x)
    if not math.isfinite(x) or (x and abs(x) < sys.float_info.min):
        raise ArithmeticError("Invalid signed scalar")
    return x


def require_close(actual, expected):
    if not np.allclose(actual, expected, atol=1e-12, rtol=1e-12,
                       equal_nan=False):
        raise ArithmeticError("Physical contraction check failed")


def interaction():
    """Return u1, uA, uB, v in the fixed vector gauge."""
    i, j = np.indices((5, 5))
    choose = np.array([math.comb(4, k) for k in range(5)])
    y = np.sqrt(choose[i] * choose[j])
    p4, p3 = np.zeros((2, 25, 25))
    for total in range(9):
        for proj, basis in ((p4, y), (p3, (i - j) * y)):
            z = np.where(i + j == total, basis, 0.0).ravel()
            norm2 = z @ z
            if norm2 > 0:
                proj += np.outer(z, z) / norm2

    require_close(p4 @ p4, p4)
    require_close(p3 @ p3, p3)
    require_close(p4 @ p3, np.zeros_like(p4))
    require_close([np.trace(p4), np.trace(p3)], [9, 7])

    U = (V0 * p4 + V1 * p3).reshape(5, 5, 5, 5)
    g = (9 * V0 + 7 * V1) / 5
    require_close(np.einsum("abib->ai", U), g * np.eye(5))

    m = np.arange(5, dtype=float) - 2
    u1 = g - np.einsum("i,j,ijji->", m, m, U) / 10

    pairs = tuple(combinations(range(5), 2))
    W = np.zeros((10, 5, 5))
    for x, (r, s) in enumerate(pairs):
        W[x, r, s], W[x, s, r] = 1.0, -1.0

    wedge = W.reshape(10, 25) / math.sqrt(2)
    P3 = wedge @ p3 @ wedge.T
    P1 = np.eye(10) - P3
    T = np.diag([m[r] + m[s] for r, s in pairs])
    require_close(P3 @ P3, P3)
    require_close(T @ P3, P3 @ T)
    require_close([np.trace(T @ T @ P3), np.trace(T @ T @ P1)],
                  [28, 2])

    A = -T / math.sqrt(30)
    B = A @ (P3 / math.sqrt(14) - math.sqrt(14) * P1)
    basis = np.stack((A, B))
    require_close(np.einsum("ixy,jxy->ij", basis, basis), np.eye(2))

    F = np.einsum("xik,yjk->ijxy", W, W)

    def apply(C):
        hole = np.einsum("abij,bjxu,uv,aivy->xy", U, F, C, F,
                         optimize=True)
        return 2 * g * C - hole

    images = np.stack((apply(A), apply(B)))
    block = np.einsum("ixy,jxy->ij", basis, images)
    require_close(block, block.T)
    require_close(images, np.einsum("ij,ixy->jxy", block, basis))
    require_close(u1, (3 * V0 + 7 * V1) / 5)
    require_close(apply(T), (u1 + 14 * V1 / 5) * T
                  - 2 * V1 * (T @ P3))
    require_close(block[0], [u1 + 14 * V1 / 15,
                             -2 * math.sqrt(14) * V1 / 15])

    uA, uB, v = block[0, 0], block[1, 1], block[0, 1]
    if not (np.all(np.isfinite([u1, uA, uB, v])) and v < 0):
        raise ArithmeticError("Invalid vector interaction")
    return tuple(float(x) for x in (u1, uA, uB, v))


def block_rate(G, beta):
    """Least binary64 upper bound on the represented dyadic block norm."""
    if (beta not in (0.5, 1.0, 2.0) or G.shape != (3, 3)
            or G.dtype != np.float64
            or not np.all(np.isfinite(G))
            or not np.array_equal(G, G.T) or not np.all(G >= 0)):
        raise ValueError("Invalid block-rate inputs")

    ratios = [float(x).as_integer_ratio() for x in G.flat]
    d = max(v for u, v in ratios)
    A = np.array([u * (d // v) for u, v in ratios],
                 dtype=object).reshape(3, 3)
    row = max(A.sum(axis=1))
    if row <= 0:
        raise ArithmeticError("Zero row norm")

    u, v = float(beta).as_integer_ratio()
    b = 1
    while b * d * v < row * u:
        A = A @ A
        b *= 2

    m = max(A.sum(axis=1))
    if m <= 0:
        raise ArithmeticError("Zero block norm")

    z = m << (64 * b)
    k = b
    while k > 1:
        z = math.isqrt(z)
        k //= 2
    q = positive(z / (d << 64))

    def covers(x):
        num, den = x.as_integer_ratio()
        return (num * d) ** b >= m * den ** b

    while not covers(q):
        q = positive(math.nextafter(q, math.inf))
    while covers(math.nextafter(q, 0.0)):
        q = positive(math.nextafter(q, 0.0))
    return q, b


def model(coefficients, beta):
    """Fixed L=1, M=0, exchange-odd folded basis."""
    u1, uA, uB, v = coefficients
    h = HFIELD
    link = -math.sqrt(3) * h
    H = np.array([[u1, link, 0.0],
                  [link, uA - 2 * h, v],
                  [0.0, v, uB + h]], dtype=np.float64)
    t = np.array([1.0, math.sqrt(3), 0.0]) / 2

    if (not np.all(np.isfinite(H)) or not np.array_equal(H, H.T)
            or not (link < 0 and v < 0)
            or not np.all(t[:2] > 0) or t[2] != 0
            or abs(t @ t - 1) > 1e-14):
        raise ArithmeticError("Invalid folded model")

    a = float(np.max(np.diag(H)))
    G = a * np.eye(3) - H
    q, b = block_rate(G, beta)
    R = G / q
    if (not np.all(np.isfinite(R)) or not np.all(R >= 0)
            or not np.array_equal(R, R.T)
            or not np.array_equal(R > 0, G > 0)
            or not np.all(R[:, :2].sum(axis=1) > 0)):
        raise ArithmeticError("Invalid transfer support")
    return H, t, q, R, b


def moments(R, t, c, order, label):
    """One physical boundary group and its reciprocal probability."""
    if (type(order) is not int or order < 0
            or type(label) is not int or label not in (0, 1)):
        raise ValueError("Invalid order or label")
    if not np.all(np.isfinite(c)):
        raise ArithmeticError("Invalid insertion")

    w = propagate(R, t, order)
    if (not np.all(np.isfinite(w)) or not np.all(w >= 0)
            or not np.all(w[:2] > 0)
            or (order == 0 and w[2] != 0)
            or (order > 0 and w[2] <= 0)
            or np.any((w > 0) & (w < sys.float_info.min))):
        raise ArithmeticError("Invalid propagated support")

    group = GROUPS[label]
    D = positive(2.0 * math.fsum(float(t[i] * w[i]) for i in group))
    K = checked(2.0 * math.fsum(float(c[i] * w[i]) for i in group))
    return D, K


def sample(path, config, coefficients):
    if config not in STAGES.values():
        raise ValueError("Unfrozen configuration")
    stream, beta, dt, discard, keep = config
    layers = int(beta / dt)
    if layers <= 0 or layers % 2 or layers * dt != beta:
        raise ValueError("Invalid midpoint mesh")

    seed = [20261221, stream, 2]
    rng = np.random.Generator(np.random.PCG64(seed))
    H, t, q, R, b = model(coefficients, beta)
    a = float(np.max(np.diag(H)))
    c = np.sum(H * t[None, :], axis=1)
    if not np.all(np.isfinite(c)) or c[2] == 0:
        raise ArithmeticError("Invalid full insertion")

    lam = positive(q * dt)
    factor = positive(math.exp(beta * (q - a)))
    den, num = [], []

    with Path(path).open("x", encoding="utf-8") as out:
        for index in range(-discard, keep):
            orders = left = right = label = None
            try:
                orders = rng.poisson(lam, size=layers).tolist()
                label = int(rng.integers(2))
                if (len(orders) != layers
                        or any(type(x) is not int or x < 0 for x in orders)):
                    raise ArithmeticError("Invalid layer orders")
                left = sum(orders[:layers // 2])
                right = sum(orders[layers // 2:])
                D, K = moments(R, t, c, left + right, label)
            except Exception:
                out.write(encode([index, orders, left, right,
                                  label, None, None]) + "\n")
                raise

            out.write(encode([index, orders, left, right,
                              label, D, K]) + "\n")
            if index >= 0:
                den.append(D)
                num.append(K)

    if len(den) != keep or len(num) != keep:
        raise ArithmeticError("Incorrect retained count")

    dbar = positive(math.fsum(den) / keep)
    total = checked(math.fsum(num))
    kbar = checked(total / keep)
    Z = positive(factor * dbar)
    K = checked(factor * kbar)
    E = checked(kbar / dbar)
    if ((total != 0 and kbar == 0)
            or (kbar != 0 and (K == 0 or E == 0))):
        raise ArithmeticError("Lost nonzero moment")

    return dict(seed=seed, parity=-1, L=1, M=0, layers=layers,
                H=H.tolist(), trial=t.tolist(), rate=q, shift=a,
                block_power=b, absolute_prefactor=factor,
                D_reduced=dbar, K_reduced=kbar, Z=Z, K=K, E=E)


def main(stage, destination):
    warnings.simplefilter("error")
    np.seterr(all="raise")
    config = STAGES[stage]
    root = Path(destination)
    if not root.is_absolute() or not root.parent.is_dir():
        raise ValueError("Absolute fresh output directory required")
    root.mkdir(mode=0o700, exist_ok=False)

    coefficients = interaction()
    stream, beta, dt, discard, keep = config
    summary = dict(method="vector-v1", stage=stage, stream=stream,
                   N=5, Ne=5, h=HFIELD, V0=V0, V1=V1, beta=beta, dt=dt,
                   discard=discard, keep=keep, rng="PCG64",
                   python=sys.version, numpy=np.__version__,
                   raw_moments="reduced", summary_Z_K="absolute",
                   columns=["index", "orders", "left", "right",
                            "label", "D", "K"])
    summary["vector"] = sample(root / "vector.jsonl", config, coefficients)
    with (root / "summary.json").open("x", encoding="utf-8") as out:
        out.write(encode(summary) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
