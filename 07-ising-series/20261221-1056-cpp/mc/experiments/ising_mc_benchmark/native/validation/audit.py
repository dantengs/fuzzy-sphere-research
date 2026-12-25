"""Private audit of a locked pilot, independent of either sampler module."""
import json
import math
import sys
from fractions import Fraction

import numpy as np

from driver import TRIALS, encode, require

GROUPS = {"boundary": ((0,), (1,), (2, 3)), "vector": ((0,), (1, 2))}
COLUMNS = ["index", "orders", "left", "right", "label", "D", "K"]


def original(raw):
    obj = json.loads(raw)
    canonical = json.dumps(obj, separators=(",", ":"), allow_nan=False) + "\n"
    require(raw == canonical.encode())
    return obj


def normal(x, *, positive=False):
    require(type(x) is float and math.isfinite(x))
    require(abs(x) >= sys.float_info.min or (not positive and x == 0))
    require(not positive or x > 0)
    return x


def check_rate(H, q, b):
    # Certify the edge just below q independently, using sequential
    # rational products on ones instead of the sampler's repeated squaring.
    a = max(row[i] for i, row in enumerate(H))
    G = [[(a if i == j else 0.0) - x for j, x in enumerate(row)]
         for i, row in enumerate(H)]
    rows = [[Fraction(x) for x in row] for row in G]
    require(all(x >= 0 for row in rows for x in row))
    bound = max(map(sum, rows)) / 2  # beta = 1/2
    block = 1
    while block < bound:
        block *= 2
    require(type(b) is int and b == block)
    w = [Fraction(1)] * len(rows)
    for _ in range(block):
        w = [sum(x * y for x, y in zip(row, w)) for row in rows]
    require(Fraction(math.nextafter(q, 0.0))**block < max(w) <= Fraction(q)**block)
    return a, [[x / q for x in row] for row in G]


def product(matrix, vector):
    # Fixed binary64 product then increasing-column addition, no fusion.
    out = []
    for row in matrix:
        acc = 0.0
        for x, y in zip(row, vector):
            acc += x * y
        out.append(acc)
    return out


def reconstruct(raw, rng, index, q, R, t, c, groups):
    orders = rng.poisson(q * .025, size=20).tolist()
    label = int(rng.integers(len(groups)))
    left, right = sum(orders[:10]), sum(orders[10:])
    w = t
    for _ in range(left + right):
        w = product(R, w)
    group = groups[label]
    D = normal(len(groups) * math.fsum(t[i] * w[i] for i in group), positive=True)
    K = normal(len(groups) * math.fsum(c[i] * w[i] for i in group))
    # Encoded equality distinguishes 0 from false, 1 from 1.0 and signed zero.
    require(encode(original(raw)) == encode([index, orders, left, right, label, D, K]))
    return D, K


def trial(path, sector, seed, model):
    H, t, q, b = model
    normal(q, positive=True)
    a, R = check_rate(H, q, b)
    c = product(H, t)
    require(t[-1] == 0.0 and c[-1] != 0.0)
    rng = np.random.Generator(np.random.PCG64(seed))
    retained = []
    with path.open("rb") as f:
        for i in range(-64, 512):
            pair = reconstruct(f.readline(), rng, i, q, R, t, c, GROUPS[sector])
            if i >= 0:
                retained.append(pair)
        require(not f.read())
    den, num = zip(*retained)
    d = normal(math.fsum(den) / 512, positive=True)
    k = normal(math.fsum(num) / 512)
    factor = normal(math.exp(0.5 * (q - a)), positive=True)
    result = dict(seed=seed, parity=1 if seed[-1] == 0 else -1, layers=20,
                  H=H, trial=t, rate=q, shift=a, block_power=b,
                  absolute_prefactor=factor, D_reduced=d, K_reduced=k,
                  Z=normal(d * factor, positive=True), K=normal(k * factor),
                  E=normal(k / d))
    require(k == 0 or (result["K"] != 0 and result["E"] != 0))
    if sector == "vector":
        result.update(L=1, M=0)
    return result


def audit(root, sector, models):
    stream = 301 if sector == "boundary" else 401
    expected = dict(method=sector + "-v1", stage="pilot", stream=stream,
                    N=5, Ne=5, h=3.160, V0=9.5, V1=2.0, beta=.5, dt=.025,
                    discard=64, keep=512, rng="PCG64", python=sys.version,
                    numpy=np.__version__, raw_moments="reduced",
                    summary_Z_K="absolute", columns=COLUMNS)
    for i, name in enumerate(TRIALS[sector]):
        seed = [20261221, stream, i if sector == "boundary" else 2]
        expected[name] = trial(root / (name + ".jsonl"), sector, seed, models[name])
    if sector == "boundary":
        expected["gap"] = normal(expected["odd"]["E"] - expected["even"]["E"])
    actual = original((root / "summary.json").read_bytes())
    require(encode(expected) == encode(actual))


def test_rejections(check_times):
    """Manufactured records only. No random generator or physical model."""
    import unittest
    from unittest.mock import Mock

    case = unittest.TestCase()
    fake = Mock()
    fake.poisson.return_value = np.zeros(20, dtype=np.int64)
    fake.integers.return_value = 1
    row = [-64, [0] * 20, 0, 0, 1, .5, 2.]

    def check(items):
        reconstruct(encode(items).encode(), fake, -64, 1., [], [1., .5, 0.],
                    [1., 2., -1.], GROUPS["vector"])

    check(row)
    for index, replacement in enumerate((-63, [0] * 19, 1, False, 0, None, 1.)):
        damaged = row.copy()
        damaged[index] = replacement
        with case.assertRaises(ValueError):
            check(damaged)
    with case.assertRaises(ValueError):
        original(b'{"key":1,"key":1}\n')
    scopes = dict(process=[5], main=[4], sample=[3], draw=[2])
    times = dict(python=scopes, native=dict(scopes, measure=[1]))
    check_times(times, "replay")
    for change in (dict(extra=[1]), dict(draw=[True]), dict(main=[]), dict(sample=[6])):
        with case.assertRaises(ValueError):
            check_times(dict(times, python=dict(scopes, **change)), "replay")
