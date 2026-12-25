"""boundary-v1: independent Poisson orders and stochastic boundary labels."""
import math
import os
import sys
import warnings
from pathlib import Path

import numpy as np

import series

HFIELD, V0, V1 = series.HFIELD, series.V0, series.V1
interaction = series.interaction
propagate = series.propagate
encode = series.encode

STAGES = {
    "pilot":  (301, 0.5, 0.025, 64, 512),
    "warm":   (302, 0.5, 0.025, 128, 512),
    "middle": (303, 1.0, 0.025, 128, 512),
    "long":   (304, 2.0, 0.025, 128, 512),
    "fine":   (305, 2.0, 0.0125, 128, 512),
}
GROUPS = ((0,), (1,), (2, 3))


def positive(x):
    if not math.isfinite(x) or x < sys.float_info.min:
        raise ArithmeticError("Invalid positive normal scalar")
    return x


def block_rate(G, beta):
    """Exact dyadic block norm, rounded upward to binary64 rate."""
    if (beta not in (0.5, 1.0, 2.0) or G.shape != (4, 4)
            or not np.all(np.isfinite(G)) or not np.all(G >= 0)):
        raise ValueError("Invalid block-rate inputs")

    # G=A/d exactly for the represented binary64 entries.
    ratios = [float(x).as_integer_ratio() for x in G.flat]
    d = max(v for u, v in ratios)
    A = np.array([u * (d // v) for u, v in ratios],
                 dtype=object).reshape(4, 4)
    row = max(A.sum(axis=1))
    if row <= 0:
        raise ArithmeticError("Zero row norm")

    u, v = float(beta).as_integer_ratio()
    b = 1
    while b * d * v < row * u:
        b *= 2
        A = A @ A

    # ||G^b||_inf = m/d^b. Integer squaring has no roundoff.
    m = max(A.sum(axis=1))
    if m <= 0:
        raise ArithmeticError("Zero block norm")

    # Obtain a lower approximation with ample fractional bits.
    z = m << (64 * b)
    k = b
    while k > 1:
        z = math.isqrt(z)
        k //= 2
    q = positive(z / (d << 64))

    def covers(x):
        num, den = x.as_integer_ratio()
        return (num * d) ** b >= m * den ** b

    # Certify the least binary64 upper bound, without a tolerance.
    while not covers(q):
        q = positive(math.nextafter(q, math.inf))
    while covers(math.nextafter(q, 0.0)):
        q = positive(math.nextafter(q, 0.0))
    return q, b


def model(parity, coefficients, beta):
    """Return H, normalized trial, rate, transfer matrix, block power."""
    H, t, _, _ = series.model(parity, coefficients)
    a = float(np.max(np.diag(H)))
    G = a * np.eye(4) - H
    if (not np.all(np.isfinite(H)) or not np.all(np.isfinite(t))
            or not np.array_equal(H, H.T)
            or not np.all(t[:3] > 0) or t[3] != 0):
        raise ArithmeticError("Invalid physical model")
    q, b = block_rate(G, beta)
    R = G / q
    if (not np.all(np.isfinite(R)) or not np.all(R >= 0)
            or not np.array_equal(R > 0, G > 0)
            or not np.all(R[:3, :3].sum(axis=1) > 0)):
        raise ArithmeticError("Invalid transfer support")
    return H, t, q, R, b


def moments(R, t, c, order, label):
    """One sampled boundary group, with its inverse probability."""
    if (type(order) is not int or order < 0
            or type(label) is not int or label not in (0, 1, 2)):
        raise ValueError("Invalid order or label")
    w = propagate(R, t, order)
    if (not np.all(np.isfinite(w)) or not np.all(w >= 0)
            or not np.all(w[:3] > 0) or (order and w[3] <= 0)):
        raise ArithmeticError("Invalid propagated support")
    group = GROUPS[label]
    D = positive(3.0 * math.fsum(float(t[i] * w[i]) for i in group))
    K = 3.0 * math.fsum(float(c[i] * w[i]) for i in group)
    if not math.isfinite(K) or (K and abs(K) < sys.float_info.min):
        raise ArithmeticError("Invalid numerator")
    return D, K


def measurement_backend(reference):
    """Select the full draw loop once per trial. Never fall back on error."""
    name = os.environ.get("ISING_MC_BACKEND", "native")
    if name == "python":
        return reference
    if name != "native":
        raise ValueError("ISING_MC_BACKEND must be native or python")
    import native
    return native.measure


def _python_measure(out, rng, lam, layers, discard, keep, R, t, c):
    den, num = [], []
    for index in range(-discard, keep):
        orders = rng.poisson(lam, size=layers).tolist()
        label = int(rng.integers(3))
        L = sum(orders[:layers // 2])
        M = sum(orders[layers // 2:])
        try:
            if (len(orders) != layers
                    or any(type(x) is not int or x < 0 for x in orders)):
                raise ArithmeticError("Invalid layer orders")
            D, K = moments(R, t, c, L + M, label)
        except Exception:
            out.write(encode([index, orders, L, M, label, None, None])
                      + "\n")
            raise
        out.write(encode([index, orders, L, M, label, D, K]) + "\n")
        if index >= 0:
            den.append(D)
            num.append(K)
    return den, num


def sample(path, trial, config, coefficients):
    if type(trial) is not int or trial not in (0, 1):
        raise ValueError("Invalid trial")
    if config not in STAGES.values():
        raise ValueError("Unfrozen configuration")
    measure = measurement_backend(_python_measure)
    stream, beta, dt, discard, keep = config
    layers = int(beta / dt)
    if layers * dt != beta or layers % 2 or layers <= 0:
        raise ValueError("Invalid midpoint mesh")

    seed = [20261221, stream, trial]
    rng = np.random.Generator(np.random.PCG64(seed))
    parity = 1 - 2 * trial
    H, t, q, R, b = model(parity, coefficients, beta)
    a = float(np.max(np.diag(H)))
    c = np.sum(H * t[None, :], axis=1)
    if not np.all(np.isfinite(c)):
        raise ArithmeticError("Invalid insertion")
    lam = positive(q * dt)
    factor = positive(math.exp(beta * (q - a)))

    with Path(path).open("x", encoding="utf-8") as out:
        den, num = measure(out, rng, lam, layers, discard, keep, R, t, c)

    if len(den) != keep or len(num) != keep:
        raise ArithmeticError("Incorrect retained count")
    dbar = positive(math.fsum(den) / keep)
    kbar = math.fsum(num) / keep
    Z = positive(factor * dbar)
    K = factor * kbar
    E = kbar / dbar
    if (not all(math.isfinite(x) for x in (kbar, K, E))
            or any(x and abs(x) < sys.float_info.min for x in (kbar, K, E))
            or (kbar != 0 and (K == 0 or E == 0))):
        raise ArithmeticError("Invalid restored moments")
    return dict(seed=seed, parity=parity, layers=layers,
                H=H.tolist(), trial=t.tolist(), rate=q, shift=a,
                block_power=b, absolute_prefactor=factor,
                D_reduced=dbar, K_reduced=kbar, Z=Z, K=K, E=E)


def main(stage, destination):
    warnings.simplefilter("error")
    np.seterr(all="raise")
    config = STAGES[stage]
    root = Path(destination)
    if not root.is_absolute():
        raise ValueError("Absolute fresh output directory required")
    measurement_backend(_python_measure)  # Preflight before creating any files.
    root.mkdir(mode=0o700, exist_ok=False)
    coefficients = interaction()
    stream, beta, dt, discard, keep = config
    summary = dict(method="boundary-v1", stage=stage, stream=stream,
                   N=5, Ne=5, h=HFIELD, V0=V0, V1=V1, beta=beta, dt=dt,
                   discard=discard, keep=keep, rng="PCG64",
                   python=sys.version, numpy=np.__version__,
                   raw_moments="reduced", summary_Z_K="absolute",
                   columns=["index", "orders", "left", "right",
                            "label", "D", "K"])
    for trial, name in enumerate(("even", "odd")):
        summary[name] = sample(root / (name + ".jsonl"), trial,
                               config, coefficients)
    summary["gap"] = summary["odd"]["E"] - summary["even"]["E"]
    if not math.isfinite(summary["gap"]):
        raise ArithmeticError("Invalid gap")
    with (root / "summary.json").open("x", encoding="utf-8") as out:
        out.write(encode(summary) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
