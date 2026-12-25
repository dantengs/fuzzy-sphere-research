"""verify_orders.py -- independent sealed series-v1 moment verification."""
import json
import math
import sys
import warnings
from decimal import Decimal, localcontext, Inexact, Rounded
from pathlib import Path

import numpy as np


STAGES = {
    "pilot":  (201, 0.5, 0.025, 64, 512),
    "warm":   (202, 0.5, 0.025, 128, 512),
    "middle": (203, 1.0, 0.025, 128, 512),
    "long":   (204, 2.0, 0.025, 128, 512),
    "fine":   (205, 2.0, 0.0125, 128, 512),
}

ZERO = Decimal(0)
ONE = Decimal(1)
U = Decimal.from_float(2.0 ** -53)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "Duplicate JSON key")
        result[key] = value
    return result


def reject_constant(_):
    raise ValueError("Nonfinite JSON constant")


def decode(line):
    return json.loads(line, object_pairs_hook=unique_object,
                      parse_constant=reject_constant)


def real(x):
    require(type(x) in (int, float) and math.isfinite(x),
            "Invalid real scalar")
    return float(x)


def binary(x):
    return Decimal.from_float(real(x))


def integer(x):
    return type(x) is int


def metadata(obj, expected):
    require(type(obj) is dict, "Invalid metadata object")
    for key, value in expected.items():
        actual = obj[key]
        require(type(actual) is type(value) and actual == value,
                "Metadata mismatch")


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), ZERO)


def matvec(A, x):
    return tuple(dot(row, x) for row in A)


def multiply(A, B):
    columns = tuple(zip(*B))
    return tuple(tuple(dot(row, col) for col in columns)
                 for row in A)


def power_action(R, n, t):
    """Binary powering, independent of the sampler's repeated matvec."""
    x = t
    base = R
    while n:
        if n & 1:
            x = matvec(base, x)
        n >>= 1
        if n:
            base = multiply(base, base)
    return x


def gamma(k):
    ku = Decimal(k) * U
    require(ku < Decimal("0.5"), "Roundoff bound unavailable")
    return ku / (ONE - ku)


class Moments:
    def __init__(self, H, t, a, q):
        self.H = tuple(tuple(binary(x) for x in row) for row in H)
        self.t = tuple(binary(x) for x in t)
        self.a = binary(a)
        self.q = binary(q)
        require(self.q > ZERO and all(x >= ZERO for x in self.t),
                "Invalid positive contraction")
        self.R = tuple(
            tuple(((self.a if i == j else ZERO) - h) / self.q
                  for j, h in enumerate(row))
            for i, row in enumerate(self.H)
        )
        require(all(x >= ZERO for row in self.R for x in row),
                "Negative projector entry")
        self.absH = tuple(tuple(abs(x) for x in row) for row in self.H)
        self.cache = {}

    def reference(self, n):
        if n not in self.cache:
            # Each source step has at most two rounding operations
            # forming R and four along a four-term dot-product path.
            # The terminal H contraction and outer dot add at most
            # eight. Extra slack covers the decimal reference arithmetic.
            g = gamma(8 * n + 20)
            w = power_action(self.R, n, self.t)
            d = dot(self.t, w)
            k = dot(self.t, matvec(self.H, w))
            envelope = dot(self.t, matvec(self.absH, w))
            next_d = dot(self.t, matvec(self.R, w))
            require(d > ZERO and next_d > ZERO,
                    "Invalid reference denominator")
            self.cache[n] = d, k, envelope, next_d, g
        return self.cache[n]

    def check(self, n, D, K):
        require(integer(n) and n >= 0, "Invalid total order")
        require(type(D) is float and type(K) is float,
                "Invalid moment representation")
        D, K = binary(D), binary(K)
        require(D > ZERO, "Nonpositive recorded denominator")
        d, k, envelope, next_d, g = self.reference(n)
        d_error = g * d
        k_error = g * envelope
        require(abs(D - d) <= d_error, "D contraction mismatch")
        require(abs(K - k) <= k_error, "K contraction mismatch")

        # Use the recorded D and the independently contracted D_(n+1).
        # This is an absolute error test, including cancellation.
        adjacent = self.a * D - self.q * next_d
        scale = abs(self.a) * d + self.q * next_d
        allowance = k_error + abs(self.a) * d_error + gamma(4) * scale
        require(abs(K - adjacent) <= allowance,
                "Adjacent-order identity mismatch")


def locked_model(obj, trial, stream, layers):
    p = 1 - 2 * trial
    metadata(obj, {"parity": p, "layers": layers})
    seed = obj["seed"]
    require(type(seed) is list and all(integer(x) for x in seed)
            and seed == [20261221, stream, trial], "Invalid seed")

    rows, vector = obj["H"], obj["trial"]
    require(type(rows) is list and len(rows) == 4
            and all(type(r) is list and len(r) == 4 for r in rows)
            and type(vector) is list and len(vector) == 4,
            "Invalid model dimensions")
    H = np.array([[real(x) for x in row] for row in rows],
                 dtype=np.float64)
    t = np.array([real(x) for x in vector], dtype=np.float64)
    a, q = real(obj["shift"]), real(obj["rate"])
    h, v1 = 3.160, 2.0

    require(np.array_equal(H, H.T), "Nonsymmetric Hamiltonian")
    require(H[0, 0] == 0.0 and H[1, 1] == 14 * v1 / 5,
            "Invalid fixed diagonal")
    require(H[0, 1] == -math.sqrt(5) * h
            and H[1, 2] == -math.sqrt(8) * h,
            "Invalid field links")
    require(all(H[i, j] == 0.0 for i in range(4)
                for j in range(4) if abs(i - j) > 1),
            "Invalid Hamiltonian sparsity")

    # Match the interaction validation tolerance in frozen series.py.
    ua = 21 * v1 / 5
    v = -math.sqrt(21) * v1 / 5
    require(abs((H[2, 2] + 3 * p * h) - ua)
            <= 1e-12 + 1e-12 * abs(ua) + 8 * math.ulp(3 * h),
            "Invalid A interaction")
    require(abs(H[2, 3] - v) <= 1e-12 + 1e-12 * abs(v),
            "Invalid interaction link")

    expected = np.sqrt([1.0, 5.0, 10.0, 0.0]) / 4
    if p == -1:
        expected *= np.array([5, 3, 1, 0]) / math.sqrt(5)
    require(np.array_equal(t, expected)
            and abs(float(t @ t) - 1.0) <= 1e-14,
            "Invalid folded trial")

    require(a == float(np.max(np.diag(H))), "Invalid shift")
    G = a * np.eye(4) - H
    require(np.all(G >= 0) and q > 0
            and q == float(np.max(G.sum(axis=1))),
            "Invalid projector rate")
    return Moments(H.tolist(), t.tolist(), a, q), H


def check_pair(even, odd):
    # Both parity models must share the same interaction block.
    h = 3.160
    require(even[2, 3] == odd[2, 3], "Inconsistent interaction link")
    for i, field in ((2, 3 * h), (3, h)):
        x = float(even[i, i])
        y = float(odd[i, i])
        scale = max(abs(x), abs(y), abs(field))
        require(abs((x + field) - (y - field))
                <= 8 * math.ulp(scale),
                "Inconsistent parity diagonals")


def check_row(row, index, layers, model):
    require(type(row) is list and len(row) == 6, "Invalid raw schema")
    slot, orders, left, right, D, K = row
    require(integer(slot) and slot == index, "Invalid draw sequence")
    require(type(orders) is list and len(orders) == layers
            and all(integer(x) and x >= 0 for x in orders),
            "Invalid layer orders")
    half = layers // 2
    require(integer(left) and integer(right)
            and left == sum(orders[:half])
            and right == sum(orders[half:]),
            "Invalid half orders")
    model.check(left + right, D, K)


def verify(stage, root):
    require(stage in STAGES and root.is_absolute() and root.is_dir(),
            "Invalid stage or directory")
    stream, beta, dt, discard, keep = STAGES[stage]
    layers = int(beta / dt)
    require(layers % 2 == 0 and layers * dt == beta, "Invalid mesh")

    summary = decode((root / "summary.json").read_text(encoding="utf-8"))
    metadata(summary, {
        "method": "series-v1", "stage": stage, "stream": stream,
        "N": 5, "Ne": 5, "h": 3.160, "V0": 9.5, "V1": 2.0,
        "beta": beta, "dt": dt, "discard": discard, "keep": keep,
        "rng": "PCG64", "numpy": "2.0.2",
        "raw_moments": "reduced", "summary_Z_K": "absolute",
        "columns": ["index", "orders", "left", "right", "D", "K"],
    })
    require(type(summary["python"]) is str
            and summary["python"].split()[0] == "3.9.25",
            "Invalid recorded Python version")

    names = ("even", "odd")
    models = [locked_model(summary[name], i, stream, layers)
              for i, name in enumerate(names)]
    check_pair(models[0][1], models[1][1])

    for name, (model, _) in zip(names, models):
        with (root / (name + ".jsonl")).open("r", encoding="utf-8") as f:
            for index in range(-discard, keep):
                line = f.readline()
                require(line.endswith("\n"), "Missing or incomplete row")
                check_row(decode(line), index, layers, model)
            require(f.readline() == "", "Unexpected additional row")


def selftest():
    # Synthetic diagonal operator with a nontrivial conditional power.
    H = [[0.5, 0, 0, 0],
         [0, 0, 0, 0],
         [0, 0, 1, 0],
         [0, 0, 0, 1]]
    model = Moments(H, [1, 0, 0, 0], 1, 1)
    good = [-1, [1, 1], 1, 1, 0.25, 0.125]
    check_row(good, -1, 2, model)
    for position, bad_value in ((4, 0.5), (5, -0.125)):
        bad = good.copy()
        bad[position] = bad_value
        try:
            check_row(bad, -1, 2, model)
        except ValueError:
            continue
        raise AssertionError("Corrupt synthetic moment accepted")


def main(args):
    warnings.simplefilter("error")
    np.seterr(all="raise")
    require(sys.version_info[:3] == (3, 9, 25)
            and np.__version__ == "2.0.2", "Runtime version mismatch")
    with localcontext() as ctx:
        ctx.prec = 80
        for signal in ctx.traps:
            ctx.traps[signal] = signal not in (Inexact, Rounded)
        if args == ["selftest"]:
            selftest()
        else:
            require(len(args) == 2, "Expected stage and absolute directory")
            verify(args[0], Path(args[1]))
    print("Moment verification passed")


if __name__ == "__main__":
    main(sys.argv[1:])
