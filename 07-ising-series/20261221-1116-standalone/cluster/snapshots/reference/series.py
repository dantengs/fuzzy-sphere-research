"""series.py — independent Poisson projector, N=Ne=5."""
import json
import math
import sys
import warnings
from itertools import combinations
from pathlib import Path

import numpy as np

HFIELD, V0, V1 = 3.160, 9.5, 2.0
STAGES = {
    "pilot":  (201, 0.5, 0.025, 64, 512),
    "warm":   (202, 0.5, 0.025, 128, 512),
    "middle": (203, 1.0, 0.025, 128, 512),
    "long":   (204, 2.0, 0.025, 128, 512),
    "fine":   (205, 2.0, 0.0125, 128, 512),
}


def interaction():
    """Ordered pair projectors and antisymmetric particle-hole tensors."""
    i, j = np.indices((5, 5))
    c = np.array([math.comb(4, k) for k in range(5)])
    y = np.sqrt(c[i] * c[j])
    p4, p3 = np.zeros((2, 25, 25))
    for s in range(9):
        for proj, basis in ((p4, y), (p3, (i - j) * y)):
            z = np.where(i + j == s, basis, 0.0).ravel()
            norm2 = z @ z
            if norm2 > 0:
                proj += np.outer(z, z) / norm2
    U = (V0 * p4 + V1 * p3).reshape(5, 5, 5, 5)
    W = np.zeros((10, 5, 5))
    for x, (a, b) in enumerate(combinations(range(5), 2)):
        W[x, a, b], W[x, b, a] = 1.0, -1.0
    wedge = W.reshape(10, 25) / math.sqrt(2)
    P3 = wedge @ p3 @ wedge.T
    P1 = np.eye(10) - P3
    A = np.eye(10) / math.sqrt(10)
    # Reverse B2 and its exchange partner together.
    B = (math.sqrt(3 / 7) * P3 - math.sqrt(7 / 3) * P1) / math.sqrt(10)
    F = np.einsum("xik,yjk->ijxy", W, W)

    def apply(C):
        hole = np.einsum("abij,bjxu,uv,aivy->xy", U, F, C, F,
                         optimize=True)
        return 2 * (9 * V0 + 7 * V1) / 5 * C - hole

    basis = np.stack((A, B))
    block = np.einsum("ixy,jxy->ij", basis, np.stack([apply(A), apply(B)]))
    expected = [21 * V1 / 5, -math.sqrt(21) * V1 / 5]
    if (not np.allclose(block[0], expected, atol=1e-12, rtol=1e-12)
            or not np.allclose(block, block.T, atol=1e-12, rtol=1e-12)
            or block[0, 1] > 0):
        raise ArithmeticError("Invalid interaction or complement phase")
    return 14 * V1 / 5, block[0, 0], block[1, 1], block[0, 1]


def model(parity, coefficients):
    if parity not in (-1, 1):
        raise ValueError("Invalid parity")
    u1, ua, ub, v = coefficients
    h, p = HFIELD, parity
    H = np.diag([0.0, u1, ua - 3 * p * h, ub - p * h])
    links = np.diag([-math.sqrt(5) * h, -math.sqrt(8) * h, v], 1)
    H += links + links.T
    t = np.sqrt([1.0, 5.0, 10.0, 0.0]) / 4
    if p == -1:
        t *= np.array([5, 3, 1, 0]) / math.sqrt(5)
    a = float(np.max(np.diag(H)))
    G = a * np.eye(4) - H
    q = float(np.max(G.sum(axis=1)))
    if (not np.all(G >= 0) or not math.isfinite(q) or q <= 0
            or abs(t @ t - 1) > 1e-14):
        raise ArithmeticError("Invalid positive projector")
    return H, t, q, G / q


def propagate(R, t, order):
    """Condition exactly on the realized order without a cutoff."""
    w = t.copy()
    for _ in range(order):
        w = np.sum(R * w[None, :], axis=1)
    return w


def encode(obj):
    return json.dumps(obj, allow_nan=False, separators=(",", ":"))


def sample(path, trial, config, coefficients):
    stream, beta, dt, discard, keep = config
    layers = int(beta / dt)
    if layers * dt != beta or layers % 2:
        raise ValueError("Invalid midpoint mesh")
    seed = [20261221, stream, trial]
    rng = np.random.Generator(np.random.PCG64(seed))
    H, t, q, R = model(1 - 2 * trial, coefficients)
    a = float(np.max(np.diag(H)))
    factor = math.exp(beta * (q - a))
    den, num = [], []
    with path.open("x", encoding="utf-8") as out:
        for index in range(-discard, keep):
            orders = rng.poisson(q * dt, size=layers).tolist()
            L, M = sum(orders[:layers // 2]), sum(orders[layers // 2:])
            w = propagate(R, t, L + M)
            D = float(np.sum(t * w))
            K = float(np.sum(t * np.sum(H * w[None, :], axis=1)))
            if not (D > 0 and math.isfinite(D) and math.isfinite(K)):
                raise ArithmeticError("Invalid conditional moments")
            out.write(encode([index, orders, L, M, D, K]) + "\n")
            if index >= 0:
                den.append(D)
                num.append(K)
    dbar, kbar = math.fsum(den) / keep, math.fsum(num) / keep
    return dict(seed=seed, parity=1 - 2 * trial, layers=layers,
                H=H.tolist(), trial=t.tolist(), rate=q, shift=a,
                absolute_prefactor=factor, D_reduced=dbar, K_reduced=kbar,
                Z=factor * dbar, K=factor * kbar, E=kbar / dbar)


def main(stage, destination):
    warnings.simplefilter("error")
    np.seterr(all="raise")
    config = STAGES[stage]
    root = Path(destination)
    if not root.is_absolute():
        raise ValueError("Absolute fresh output directory required")
    root.mkdir(mode=0o700, exist_ok=False)
    coefficients = interaction()
    stream, beta, dt, discard, keep = config
    summary = dict(method="series-v1", stage=stage, stream=stream,
                   N=5, Ne=5, h=HFIELD, V0=V0, V1=V1, beta=beta, dt=dt,
                   discard=discard, keep=keep, rng="PCG64",
                   python=sys.version, numpy=np.__version__,
                   raw_moments="reduced", summary_Z_K="absolute",
                   columns=["index", "orders", "left", "right", "D", "K"])
    for trial, name in enumerate(("even", "odd")):
        summary[name] = sample(root / (name + ".jsonl"), trial,
                               config, coefficients)
    summary["gap"] = summary["odd"]["E"] - summary["even"]["E"]
    with (root / "summary.json").open("x", encoding="utf-8") as out:
        out.write(encode(summary) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
