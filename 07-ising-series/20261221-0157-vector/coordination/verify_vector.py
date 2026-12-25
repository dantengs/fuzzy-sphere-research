"""verify_vector.py -- independent sealed vector-v1 raw verification.

Pure helper dependency: immutable verify_boundary.py
595af8a9cdf10ae43198c4e6d846a665a04319a36542be369db9ee935784dd37
and its unchanged verify_orders.py dependency.

The represented binary64 projector determines the certified rate.
Exact rational aI-H determines the physical moment identities.
The locked interaction assembly requires separate signed validation.
Source-only draft. No execution or stage authority.
"""
import math
import sys
import warnings
from decimal import localcontext, Inexact, Rounded
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from verify_boundary import (
    require, integer, metadata, decode, scalar, normal, gamma,
    dot, mv, projector, represented, restoration, check_summary,
    U, TINY,
)


STAGES = {
    "pilot":  (401, 0.5, 0.025, 64, 512),
    "warm":   (402, 0.5, 0.025, 128, 512),
    "middle": (403, 1.0, 0.025, 128, 512),
    "long":   (404, 2.0, 0.025, 128, 512),
    "fine":   (405, 2.0, 0.0125, 128, 512),
}
GROUPS = ((0,), (1, 2))


def certify_rate(G, beta, block_power, rate):
    """Exact sequential row-norm certificate without matrix squaring."""
    q0 = max(map(sum, G))
    require(q0 > 0, "Invalid initial row norm")
    b = 1
    while b < beta * q0:
        b *= 2
    require(integer(block_power) and block_power == b,
            "Incorrect dyadic block power")

    scale = Q(1)
    while scale < q0:
        scale *= 2
    A = tuple(tuple(x / scale for x in row) for row in G)
    x = (Q(1),) * 3
    for _ in range(b):
        x = mv(A, x)
        require(all(y >= 0 for y in x) and 0 < max(x) <= 1,
                "Invalid scaled block recurrence")
    norm = max(x) * scale ** b

    q = normal(rate)
    require(q > 0, "Nonpositive rate")
    previous = Q.from_float(math.nextafter(rate, 0.0))
    require(previous ** b < norm <= q ** b,
            "Rate coverage or minimality failure")
    return q


def checked_product(x, y):
    """Check a signed binary64 product against its exact value."""
    exact = x * y
    rounded = normal(float(exact))
    require((exact == 0) == (rounded == 0)
            and abs(rounded - exact) <= U * abs(exact),
            "Product range or rounding failure")
    return rounded


def close_source(x, expected):
    require(abs(x - expected) <= 1e-12 + 1e-12 * abs(expected),
            "Inconsistent physical coefficient")


def locked_model(obj, seed, layers, beta, dt):
    require(type(obj) is dict and set(obj) == {
        "seed", "parity", "L", "M", "layers", "H", "trial",
        "rate", "shift", "block_power", "absolute_prefactor",
        "D_reduced", "K_reduced", "Z", "K", "E",
    }, "Invalid vector summary schema")
    metadata(obj, {"parity": -1, "L": 1, "M": 0, "layers": layers})
    require(type(obj["seed"]) is list
            and all(integer(x) for x in obj["seed"])
            and obj["seed"] == seed, "Invalid vector seed")
    normal(obj["E"])

    rows, vector = obj["H"], obj["trial"]
    require(type(rows) is list and len(rows) == 3
            and all(type(r) is list and len(r) == 3 for r in rows)
            and type(vector) is list and len(vector) == 3,
            "Invalid folded dimensions")
    H = tuple(tuple(normal(x) for x in row) for row in rows)
    t = tuple(normal(x) for x in vector)
    a = normal(obj["shift"])
    require(H == tuple(zip(*H)) and a == max(H[i][i] for i in range(3)),
            "Invalid symmetry or shift")

    h, v0, v1 = 3.160, 9.5, 2.0
    require(vector == [0.5, math.sqrt(3) / 2, 0.0]
            and abs(dot(t, t) - 1) <= Q(1, 10 ** 14),
            "Invalid coherent vector trial")
    require(rows[0][1] == -math.sqrt(3) * h
            and H[0][2] == 0 and H[1][2] < 0,
            "Invalid vector links or gauge")
    close_source(rows[0][0], (3 * v0 + 7 * v1) / 5)
    expected_a = rows[0][0] + 14 * v1 / 15
    require(abs((rows[1][1] + 2 * h) - expected_a)
            <= 1e-12 + 1e-12 * abs(expected_a) + 4 * math.ulp(2 * h),
            "Invalid corrected vector interaction")
    close_source(rows[1][2], -2 * math.sqrt(14) * v1 / 15)

    # uB is supplied by the separately validated Frobenius contraction.
    # Positivity and the six ordered unlike-spin pairs give its range.
    ub = rows[2][2] - h
    require(0 <= ub <= 6 * max(v0, v1) + 1e-12,
            "Invalid B-sector interaction range")

    G = represented(projector(H, a))
    q = certify_rate(G, scalar(beta), obj["block_power"], obj["rate"])
    lam = checked_product(q, scalar(dt))
    require(lam > 0, "Invalid Poisson parameter")
    factor = restoration(scalar(beta), q, a, obj["absolute_prefactor"])
    require(obj["absolute_prefactor"] == math.exp(
        beta * (obj["rate"] - obj["shift"])),
        "Inconsistent binary64 restoration")
    return Vector(H, t, a, q), factor, float(lam)


class Vector:
    def __init__(self, H, t, a, q):
        self.H, self.t, self.a, self.q = H, t, a, q
        require(q > 0 and H == tuple(zip(*H))
                and t[0] > 0 and t[1] > 0 and t[2] == 0,
                "Invalid vector support")
        G = projector(H, a)
        G0 = represented(G)
        self.R = tuple(tuple(x / q for x in row) for row in G)
        self.R0 = tuple(tuple(x / q for x in row) for row in G0)

        for row in self.R0:
            require(any(x > 0 for x in row[:2]),
                    "Missing transfer support")
            for x in row:
                y = normal(float(x))
                require((y > 0) == (x > 0)
                        and abs(y - x) <= U * x,
                        "Invalid represented transfer")

        self.c = mv(H, t)
        self.envelope = mv(tuple(tuple(abs(x) for x in row)
                                 for row in H), t)
        require(self.c[2] == H[2][1] * t[1] != 0,
                "Missing third insertion component")
        self.hnorm = max(sum(map(abs, row)) for row in H)
        self.norm2 = dot(t, t)
        self.powers = [t]
        self.block_w = t
        self.cache = {}

    def power(self, n):
        """Exact rational physical and represented-G recurrences."""
        while len(self.powers) <= n:
            step = len(self.powers)
            w = mv(self.R, self.powers[-1])
            w0 = mv(self.R0, self.block_w)
            require(all(x > 0 for x in w)
                    and all(x > 0 for x in w0),
                    "Positive-order support failure")
            require(dot(w0, w0) <= self.norm2,
                    "Certified contraction bound violated")

            # G0 differs from exact aI-H by one rounded subtraction.
            growth = 1 + gamma(step)
            require(all(x <= growth * y for x, y in zip(w, w0))
                    and dot(w, w) <= growth ** 2 * self.norm2,
                    "Projector perturbation bound violated")

            # Relative to represented G0/q, each propagation step has
            # one quotient, one product and at most two additions.
            g0 = gamma(4 * step)
            require(all(x * (1 - g0) >= TINY for x in w0),
                    "Unresolved propagated component range")
            self.powers.append(w)
            self.block_w = w0
        return self.powers[n]

    def grouped(self, n):
        if n in self.cache:
            return self.cache[n]
        w = self.power(n)
        require(w[0] > 0 and w[1] > 0
                and (w[2] == 0 if n == 0 else w[2] > 0),
                "Invalid order support")
        growth = 1 + gamma(n)
        pairs = []
        for group in GROUPS:
            d = 2 * sum(self.t[i] * w[i] for i in group)
            k = 2 * sum(self.c[i] * w[i] for i in group)
            env = 2 * sum(self.envelope[i] * w[i] for i in group)
            require(0 < d <= 2 * self.norm2 * growth
                    and abs(k) <= 2 * self.hnorm * self.norm2 * growth
                    and abs(k) <= env,
                    "Grouped contraction bound violated")
            pairs.append((d, k, env))

        if n:
            require(pairs[1][1] - 2 * self.c[1] * w[1]
                    == 2 * self.c[2] * w[2] != 0,
                    "Third insertion contribution missing")

        # Complete the two-label partition even if only one label
        # occurs in the evidence at this particular order.
        dbar = sum(x[0] for x in pairs) / 2
        kbar = sum(x[1] for x in pairs) / 2
        require(dbar == dot(self.t, w)
                and kbar == dot(self.t, mv(self.H, w)),
                "Complete label contraction mismatch")
        next_w = self.power(n + 1)
        next_d = sum(2 * sum(self.t[i] * next_w[i] for i in group)
                     for group in GROUPS) / 2
        require(kbar == self.a * dbar - self.q * next_d,
                "Averaged adjacent-order identity mismatch")
        self.cache[n] = tuple(pairs)
        return self.cache[n]

    def check(self, left, right, label, D, K, factor):
        require(integer(left) and left >= 0
                and integer(right) and right >= 0
                and integer(label) and label in (0, 1),
                "Invalid half order or label")
        D, K = normal(D), normal(K)
        require(D > 0, "Nonpositive recorded denominator")
        n = left + right
        pairs = self.grouped(n)
        d, k, env = pairs[label]

        # Exact midpoint identity applies to the complete partition.
        x, y = self.power(left), self.power(right)
        require(dot(x, y) == sum(p[0] for p in pairs) / 2
                and dot(x, mv(self.H, y)) == sum(p[1] for p in pairs) / 2,
                "Midpoint contraction mismatch")

        # Five roundings per physical propagation path include G
        # subtraction. The fixed allowance covers Ht, products,
        # two-term fsum and reciprocal-probability scaling.
        # The unsigned envelope protects signed cancellation in K.
        g = gamma(5 * n + 16)
        require(d * (1 - g) >= TINY,
                "Unresolved grouped denominator range")
        require(abs(D - d) <= g * d, "Grouped D mismatch")
        require(abs(K - k) <= g * env, "Grouped K mismatch")

        # Check range and absolute restoration for every draw,
        # including discarded observations.
        F, flo, fhi, ferr = factor
        for raw, exact, error in ((D, d, g * d), (K, k, g * env)):
            restored = checked_product(F, raw)
            bounds = (flo * exact, fhi * exact)
            allowance = (F * error + ferr * abs(exact)
                         + gamma(1) * abs(F * raw))
            require(min(bounds) - allowance <= restored
                    <= max(bounds) + allowance,
                    "Individual restoration mismatch")
        return D, K, d, k, g * d, g * env


def check_row(row, slot, layers, expected_orders, expected_label,
              model, factor):
    require(type(row) is list and len(row) == 7, "Invalid raw schema")
    index, orders, left, right, label, D, K = row
    require(integer(index) and index == slot,
            "Missing or duplicate draw slot")
    require(type(orders) is list and len(orders) == layers
            and all(integer(x) and x >= 0 for x in orders),
            "Invalid layer orders")
    require(integer(label) and label in (0, 1)
            and orders == expected_orders and label == expected_label,
            "Random stream mismatch")
    half = layers // 2
    require(integer(left) and integer(right)
            and left == sum(orders[:half])
            and right == sum(orders[half:]),
            "Incorrect half sums")
    return model.check(left, right, label, D, K, factor)


def read_rows(f, discard, keep, layers, replay, model, factor):
    retained = []
    for index in range(-discard, keep):
        line = f.readline()
        require(line.endswith("\n"), "Incomplete raw record")
        row = decode(line)
        orders, label = replay()
        result = check_row(row, index, layers, orders, label, model, factor)
        if index >= 0:
            retained.append(result)
    require(f.readline() == "", "Unexpected extra record")
    return retained


def check_energy(obj):
    d = obj["D_reduced"]
    k = obj["K_reduced"]
    e = obj["E"]
    require(normal(d) > 0, "Invalid energy denominator")
    normal(k)
    normal(e)
    expected = k / d
    normal(expected)
    require(e == expected and (k == 0 or e != 0),
            "Energy mismatch or lost nonzero numerator")


def verify(stage, root):
    require(stage in STAGES and root.is_absolute() and root.is_dir(),
            "Invalid stage or directory")
    stream, beta, dt, discard, keep = STAGES[stage]
    layers = int(beta / dt)
    require(layers > 0 and layers % 2 == 0 and layers * dt == beta,
            "Invalid midpoint mesh")
    text = (root / "summary.json").read_text(encoding="utf-8")
    require(text.endswith("\n"), "Incomplete summary")
    s = decode(text)
    expected = {
        "method": "vector-v1", "stage": stage, "stream": stream,
        "N": 5, "Ne": 5, "h": 3.160, "V0": 9.5, "V1": 2.0,
        "beta": beta, "dt": dt, "discard": discard, "keep": keep,
        "rng": "PCG64", "numpy": "2.0.2",
        "raw_moments": "reduced", "summary_Z_K": "absolute",
        "columns": ["index", "orders", "left", "right", "label", "D", "K"],
    }
    require(type(s) is dict and set(s) == set(expected) | {"python", "vector"},
            "Invalid stage summary schema")
    metadata(s, expected)
    require(type(s["python"]) is str
            and s["python"].split()[:1] == ["3.9.25"],
            "Invalid recorded Python version")

    seed = [20261221, stream, 2]
    obj = s["vector"]
    model, factor, lam = locked_model(obj, seed, layers, beta, dt)
    rng = np.random.Generator(np.random.PCG64(seed))

    def replay():
        # Authenticate precisely the recorded stream, with no additional
        # draws, alternative seeds or physical sampling.
        orders = rng.poisson(lam, size=layers).tolist()
        return orders, int(rng.integers(2))

    with (root / "vector.jsonl").open("r", encoding="utf-8") as f:
        retained = read_rows(f, discard, keep, layers, replay, model, factor)

    check_summary(obj, retained, factor)
    for j, key in enumerate(("D_reduced", "K_reduced")):
        total = math.fsum(float(r[j]) for r in retained)
        normal(total)
        mean = total / keep
        normal(mean)
        require((total == 0 or mean != 0) and obj[key] == mean,
                "Retained binary64 mean mismatch")
    check_energy(obj)


def selftest():
    """Synthetic signed three-site fixture, entirely in memory."""
    from io import StringIO

    def rejected(fn, *args):
        try:
            fn(*args)
        except ValueError:
            return
        raise AssertionError("Corrupted synthetic evidence accepted")

    H = ((Q(2), Q(-1), Q(0)),
         (Q(-1), Q(0), Q(-1)),
         (Q(0), Q(-1), Q(2)))
    t = (Q(1, 2), Q(1, 2), Q(0))
    a, beta = Q(2), Q(1, 4)
    G = represented(projector(H, a))
    q = certify_rate(G, beta, 1, 4.0)
    rejected(certify_rate, G, beta, 1, math.nextafter(4.0, 0.0))
    rejected(certify_rate, G, beta, 1, math.nextafter(4.0, math.inf))
    rejected(certify_rate, G, beta, 2, 4.0)
    require(represented(((Q(1) + U,),)) == ((Q(1),),),
            "Incorrect dyadic tie rounding")

    model = Vector(H, t, a, q)
    F = math.exp(0.5)
    factor = restoration(beta, q, a, F)
    good = [-1, [1, 0], 1, 0, 1, 0.375, -0.5]
    check_row(good, -1, 2, [1, 0], 1, model, factor)
    model.check(0, 0, 0, 0.5, 0.5, factor)
    model.check(0, 0, 1, 0.5, -0.5, factor)

    for position, value in ((4, 0), (4, True), (4, 2),
                            (5, 0.5), (6, 0.5), (6, -0.375),
                            (5, None), (2, 0)):
        bad = good.copy()
        bad[position] = value
        rejected(check_row, bad, -1, 2, [1, 0], 1, model, factor)
    rejected(check_row, good, -1, 2, [0, 1], 1, model, factor)
    rejected(model.check, 1, 0, 0, 0.375, -0.5, factor)

    first = "[-1,[1,0],1,0,1,0.375,-0.5]\n"
    last = "[0,[0,0],0,0,0,0.5,0.5]\n"

    def fixture(text):
        expected = iter((([1, 0], 1), ([0, 0], 0)))
        return read_rows(StringIO(text), 1, 1, 2,
                         expected.__next__, model, factor)

    retained = fixture(first + last)
    require(len(retained) == 1 and retained[0][:2] == (Q(1, 2), Q(1, 2)),
            "Incorrect discard accounting")
    for text in (first, last, first + first, first + last + last,
                 first + last.rstrip("\n"),
                 first + "[0,[0,0],0,0,0,null,null]\n"):
        rejected(fixture, text)

    summary = dict(D_reduced=0.5, K_reduced=0.5,
                   Z=F * 0.5, K=F * 0.5, E=1.0)
    check_summary(summary, retained, factor)
    check_energy(summary)
    for key in ("D_reduced", "K_reduced", "Z", "K"):
        bad = dict(summary)
        bad[key] *= 2.0
        rejected(check_summary, bad, retained, factor)
    rejected(check_energy, dict(summary, E=math.nextafter(1.0, math.inf)))
    rejected(check_energy, dict(summary, E=0.0))
    rejected(check_energy, dict(summary, E=-1.0))
    check_energy(dict(summary, K_reduced=-0.5, E=-1.0))
    check_energy(dict(summary, K_reduced=0.0, E=0.0))
    rejected(check_energy, dict(summary, D_reduced=sys.float_info.max,
                                K_reduced=sys.float_info.min, E=0.0))
    rejected(restoration, beta, q, a, F * 2.0)
    rejected(decode, '{"x":1,"x":2}')
    rejected(decode, "[1e999]")
    rejected(decode, "[1e-999]")


def main(args):
    warnings.simplefilter("error")
    np.seterr(all="raise")
    require(sys.version_info[:3] == (3, 9, 25)
            and np.__version__ == "2.0.2", "Runtime version mismatch")
    with localcontext() as ctx:
        ctx.prec = 100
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
