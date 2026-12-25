"""verify_boundary.py -- independent sealed boundary-v1 verification.

Requires the unchanged sibling verify_orders.py with SHA-256
e1665b9d2cfa5db6e50383bcd2262f872e0b6c78d285049bf882808bb6f74cf8.

Arithmetic interface:
  The rate uses G rounded entrywise to binary64.
  The physical identity uses exact rational aI-H.
  Both transfer recurrences use the same certified binary64 q.
  q is the least binary64 upper bound on the exact block root.
  Propagation uses ordinary binary64 nonnegative contractions.
  Restored summaries use fsum, division and binary64 multiplication.
"""
import math
import sys
import warnings
from decimal import Decimal, localcontext, Inexact, Rounded
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

import verify_orders as helper
from verify_orders import require, integer, metadata


def parse_float(token):
    x = float(token)
    require(math.isfinite(x) and (x != 0.0 or Decimal(token).is_zero()),
            "JSON floating-point range loss")
    return x


def decode(line):
    return helper.json.loads(line, object_pairs_hook=helper.unique_object,
                             parse_constant=helper.reject_constant,
                             parse_float=parse_float)


GROUPS = ((0,), (1,), (2, 3))
U = Q(1, 2 ** 53)
TINY = Q.from_float(sys.float_info.min)


def scalar(x):
    require(type(x) is float and math.isfinite(x),
            "Invalid binary64 scalar")
    return Q.from_float(x)


def normal(x):
    y = scalar(x)
    require(not y or abs(y) >= TINY, "Subnormal recorded scalar")
    return y


def gamma(k):
    z = k * U
    require(z < Q(1, 2), "Unresolved roundoff bound")
    return z / (1 - z)


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Q(0))


def mv(A, x):
    return tuple(dot(row, x) for row in A)


def projector(H, a):
    G = tuple(tuple((a if i == j else 0) - h
                    for j, h in enumerate(row))
              for i, row in enumerate(H))
    require(all(x >= 0 for row in G for x in row),
            "Negative projector entry")
    return G


def represented(G):
    # Round each exact dyadic subtraction once to binary64.
    result = tuple(tuple(normal(float(x)) for x in row) for row in G)
    for row, rounded in zip(G, result):
        for x, y in zip(row, rounded):
            require((x > 0) == (y > 0)
                    and abs(x - y) <= U * abs(x),
                    "Projector rounding or support loss")
    return result


def certify_rate(G, beta, block_power, rate):
    """Exact scaled sequential recurrence, independent of squaring."""
    q0 = max(map(sum, G))
    require(q0 > 0, "Invalid initial row norm")
    b = 1
    while b < beta * q0:
        b *= 2
    require(integer(block_power) and block_power == b,
            "Incorrect dyadic block")

    # Exact rational singleton intervals avoid endpoint ambiguity.
    # Use a dyadic scale to keep the recurrence well scaled.
    scale = Q(1)
    while scale < q0:
        scale *= 2
    A = tuple(tuple(x / scale for x in row) for row in G)
    x = (Q(1),) * 4
    for _ in range(b):
        x = mv(A, x)
        require(0 < max(x) <= 1, "Invalid scaled block recurrence")
    block_norm = max(x) * scale ** b

    q = normal(rate)
    require(q > 0, "Nonpositive proposal rate")
    prev = Q.from_float(math.nextafter(rate, -math.inf))
    require(prev ** b < block_norm <= q ** b,
            "Uncertified upward-rounded proposal rate")
    return q


def exp_interval(x):
    """Outward enclosure of exp(x) for an exact dyadic argument."""
    with localcontext() as ctx:
        ctx.prec = 100
        z = Decimal(x.numerator) / Decimal(x.denominator)
        lo = z.next_minus().exp().next_minus()
        hi = z.next_plus().exp().next_plus()
        return Q(lo), Q(hi)


def restoration(beta, q, a, recorded):
    F = normal(recorded)
    require(F > 0, "Nonpositive restoration factor")
    x = beta * (q - a)
    lo, hi = exp_interval(x)

    # Two rounded arithmetic operations form the exponent argument.
    # Allow two ulps for the platform exp implementation.
    dx = gamma(2) * abs(x)
    lower = exp_interval(x - dx)[0]
    upper = exp_interval(x + dx)[1]
    pad = 2 * Q.from_float(math.ulp(recorded))
    require(lower - pad <= F <= upper + pad,
            "Restoration factor mismatch")
    return F, lo, hi, max(abs(F - lo), abs(F - hi))


def locked_trial(obj, trial, stream, layers, beta):
    # Reuse only the original tensor/trial consistency checks.
    # Supply their expected row norm in a private copy because
    # boundary-v1 stores a different proposal rate.
    require(type(obj) is dict and set(obj) == {
        "seed", "parity", "layers", "H", "trial", "rate", "shift",
        "block_power", "absolute_prefactor", "D_reduced",
        "K_reduced", "Z", "K", "E",
    }, "Invalid trial summary schema")
    normal(obj["E"])
    rows = obj["H"]
    vector = obj["trial"]
    require(type(rows) is list and len(rows) == 4
            and all(type(r) is list and len(r) == 4 for r in rows)
            and type(vector) is list and len(vector) == 4,
            "Invalid operator dimensions")
    H = tuple(tuple(scalar(x) for x in row) for row in rows)
    t = tuple(scalar(x) for x in vector)
    a = scalar(obj["shift"])
    G = projector(H, a)

    old = dict(obj)
    old["rate"] = float(np.max(
        (obj["shift"] * np.eye(4) - np.array(rows)).sum(axis=1)))
    _, matrix = helper.locked_model(old, trial, stream, layers)

    rounded = represented(G)
    q = certify_rate(rounded, beta, obj["block_power"], obj["rate"])
    for row in rounded:
        for x in row:
            y = normal(float(x / q))
            require((x > 0) == (y > 0)
                    and abs(y - x / q) <= U * (x / q),
                    "Transfer rounding or support loss")
    factor = restoration(beta, q, a, obj["absolute_prefactor"])
    return Boundary(H, t, a, q), matrix, factor


class Boundary:
    def __init__(self, H, t, a, q):
        self.H, self.t, self.a, self.q = H, t, a, q
        require(q > 0 and all(x > 0 for x in t[:3]) and t[3] == 0,
                "Invalid boundary support")
        G = projector(H, a)
        self.R = tuple(tuple(x / q for x in row) for row in G)
        self.R_block = tuple(tuple(x / q for x in row)
                             for row in represented(G))
        self.block_w = t
        self.c = mv(H, t)
        self.abs_c = mv(tuple(tuple(abs(x) for x in row)
                              for row in H), t)
        require(self.c[3] == H[3][2] * t[2] and self.c[3] != 0,
                "Missing fourth insertion component")
        self.hnorm = max(sum(map(abs, row)) for row in H)
        self.tnorm2 = dot(t, t)
        self.powers = [t]
        self.cache = {}

    def power(self, n):
        while len(self.powers) <= n:
            w = mv(self.R, self.powers[-1])
            require(all(x >= 0 for x in w), "Negative power component")
            require(all(x > 0 for x in w[:3]) and w[3] > 0,
                    "Lost boundary support")
            block_w = mv(self.R_block, self.block_w)
            require(dot(block_w, block_w) <= self.tnorm2,
                    "Certified block contraction violated")
            n_step = len(self.powers)
            growth = 1 + gamma(n_step)
            require(all(0 <= x <= growth * y
                        for x, y in zip(w, block_w)),
                    "Physical projector perturbation bound violated")
            require(dot(w, w) <= growth ** 2 * self.tnorm2,
                    "Physical power bound violated")
            self.block_w = block_w
            self.powers.append(w)
        return self.powers[n]

    def grouped(self, n):
        if n in self.cache:
            return self.cache[n]
        w = self.power(n)
        require((w[3] == 0) == (n == 0),
                "Incorrect fourth-component support")
        result = []
        for indices in GROUPS:
            d = 3 * sum(self.t[i] * w[i] for i in indices)
            k = 3 * sum(self.c[i] * w[i] for i in indices)
            envelope = 3 * sum(self.abs_c[i] * w[i] for i in indices)
            growth = 1 + gamma(n)
            require(0 < d <= 3 * self.tnorm2 * growth,
                    "Invalid grouped weight")
            require(abs(k) <= 3 * self.hnorm * self.tnorm2 * growth,
                    "Invalid grouped numerator bound")
            result.append((d, k, envelope))

        # Average the entire label partition for this order,
        # independently of which labels appeared in the raw file.
        dbar = sum(r[0] for r in result) / 3
        kbar = sum(r[1] for r in result) / 3
        require(dbar == dot(self.t, w)
                and kbar == dot(self.t, mv(self.H, w)),
                "Boundary partition mismatch")
        next_w = self.power(n + 1)
        next_d = sum(3 * sum(self.t[i] * next_w[i] for i in group)
                     for group in GROUPS) / 3
        require(kbar == self.a * dbar - self.q * next_d,
                "Averaged adjacent-order identity mismatch")
        if n:
            require(result[2][1] - 3 * self.c[2] * w[2]
                    == 3 * self.c[3] * w[3] != 0,
                    "Fourth insertion contribution missing")
        self.cache[n] = tuple(result)
        return self.cache[n]

    def check(self, n, label, D, K):
        require(integer(n) and n >= 0, "Invalid total order")
        require(integer(label) and 0 <= label < 3, "Invalid label")
        D, K = normal(D), normal(K)
        require(D > 0, "Nonpositive recorded weight")
        # Per propagation step allow two operations forming R,
        # a four-term dot product and two spare roundings.
        # The fixed allowance covers Ht, grouping and scaling.
        # Absolute Ht envelopes cover signed cancellation in K.
        g = gamma(8 * n + 20)
        d, k, envelope = self.grouped(n)[label]
        require(d * (1 - g) >= TINY, "Unresolved denominator range")
        require(abs(D - d) <= g * d, "Grouped D mismatch")
        require(abs(K - k) <= g * envelope, "Grouped K mismatch")
        return D, K, d, k, g * d, g * envelope


def check_row(row, slot, layers, model):
    require(type(row) is list and len(row) == 7, "Invalid raw schema")
    index, orders, left, right, label, D, K = row
    require(integer(index) and index == slot, "Invalid draw sequence")
    require(type(orders) is list and len(orders) == layers
            and all(integer(x) and x >= 0 for x in orders),
            "Invalid layer orders")
    half = layers // 2
    require(integer(left) and integer(right)
            and left == sum(orders[:half])
            and right == sum(orders[half:]),
            "Incorrect half orders")
    return model.check(left + right, label, D, K)


def check_summary(obj, retained, factor):
    F, flo, fhi, ferr = factor
    m = len(retained)
    require(m > 0, "Missing retained moments")
    for j, (reduced, absolute) in enumerate(
            (("D_reduced", "Z"), ("K_reduced", "K"))):
        raw = sum(r[j] for r in retained) / m
        magnitude = sum(abs(r[j]) for r in retained) / m
        exact = sum(r[j + 2] for r in retained) / m
        propagation = sum(r[j + 4] for r in retained) / m
        reported = normal(obj[reduced])
        restored = normal(obj[absolute])

        # fsum followed by division, allowing double rounding.
        summation = gamma(4) * magnitude
        require(abs(reported - raw) <= summation,
                "Reduced summary mismatch")
        require(abs(reported - exact) <= propagation + summation,
                "Independent reduced moment mismatch")
        product_error = gamma(1) * abs(F * reported)
        require(restored == normal(float(F * reported))
                and (reported == 0 or restored != 0)
                and abs(restored - F * reported) <= product_error,
                "Restored product mismatch")

        # Compare directly with the independently enclosed absolute
        # moment, preserving the sign of the numerator.
        endpoints = (flo * exact, fhi * exact)
        allowance = (F * (propagation + summation)
                     + ferr * abs(exact) + product_error)
        require(min(endpoints) - allowance <= restored
                <= max(endpoints) + allowance,
                "Independent absolute moment mismatch")
        if j == 0:
            require(reported > 0 and restored > 0,
                    "Nonpositive restored denominator")


def read_rows(f, discard, keep, layers, model):
    retained = []
    for index in range(-discard, keep):
        line = f.readline()
        require(line.endswith("\n"), "Incomplete raw record")
        result = check_row(decode(line), index, layers, model)
        if index >= 0:
            retained.append(result)
    require(f.readline() == "", "Unexpected additional record")
    return retained


def verify(stage, root):
    require(stage in helper.STAGES and root.is_absolute()
            and root.is_dir(), "Invalid stage or directory")
    old_stream, beta, dt, discard, keep = helper.STAGES[stage]
    stream = old_stream + 100
    layers = int(beta / dt)
    require(layers % 2 == 0 and layers * dt == beta, "Invalid mesh")
    text = (root / "summary.json").read_text(encoding="utf-8")
    require(text.endswith("\n"), "Incomplete summary")
    s = decode(text)
    require(type(s) is dict and set(s) == {
        "method", "stage", "stream", "N", "Ne", "h", "V0", "V1",
        "beta", "dt", "discard", "keep", "rng", "python", "numpy",
        "raw_moments", "summary_Z_K", "columns", "even", "odd", "gap",
    }, "Invalid stage summary schema")
    scalar(s["gap"])
    metadata(s, {
        "method": "boundary-v1", "stage": stage, "stream": stream,
        "N": 5, "Ne": 5, "h": 3.160, "V0": 9.5, "V1": 2.0,
        "beta": beta, "dt": dt, "discard": discard, "keep": keep,
        "rng": "PCG64", "numpy": "2.0.2",
        "raw_moments": "reduced", "summary_Z_K": "absolute",
        "columns": ["index", "orders", "left", "right", "label", "D", "K"],
    })
    require(type(s["python"]) is str
            and s["python"].split()[0] == "3.9.25",
            "Invalid recorded runtime")
    names = ("even", "odd")
    models = [locked_trial(s[name], i, stream, layers, scalar(beta))
              for i, name in enumerate(names)]
    helper.check_pair(models[0][1], models[1][1])

    for name, (model, _, factor) in zip(names, models):
        with (root / (name + ".jsonl")).open("r", encoding="utf-8") as f:
            retained = read_rows(f, discard, keep, layers, model)
        check_summary(s[name], retained, factor)


def selftest():
    # Synthetic nearest-neighbour matrix with nonzero fourth insertion.
    H = tuple(tuple(Q(-1 if abs(i - j) == 1 else 0)
                    for j in range(4)) for i in range(4))
    t = (Q(1, 2), Q(1, 2), Q(1, 2), Q(0))
    q = certify_rate(projector(H, Q(0)), Q(1, 2), 1, 2.0)
    model = Boundary(H, t, Q(0), q)
    good = [-1, [1, 0], 1, 0, 2, 0.375, -0.75]
    check_row(good, -1, 2, model)
    check_row([0, [0, 0], 0, 0, 0, 0.75, -0.75], 0, 2, model)
    for position, value in ((4, 1), (4, 3), (4, True),
                            (5, 0.5), (6, -0.375), (6, 0.75)):
        bad = good.copy()
        bad[position] = value
        try:
            check_row(bad, -1, 2, model)
        except ValueError:
            continue
        raise AssertionError("Corrupted synthetic record accepted")
    from io import StringIO

    def rejected(fn, *args):
        try:
            fn(*args)
        except ValueError:
            return
        raise AssertionError("Invalid synthetic evidence accepted")

    rejected(certify_rate, represented(projector(H, Q(0))),
             Q(1, 2), 1, math.nextafter(2.0, math.inf))
    rejected(certify_rate, represented(projector(H, Q(0))),
             Q(1, 2), 1, math.nextafter(2.0, 0.0))

    # A nonrepresentable exact subtraction must round before certification.
    x = Q(1) + U
    require(represented(((x,),)) == ((Q(1),),),
            "Incorrect binary64 tie rounding")

    discard = "[-1,[1,0],1,0,2,0.375,-0.75]\n"
    retained = "[0,[0,0],0,0,0,0.75,-0.75]\n"
    rows = read_rows(StringIO(discard + retained), 1, 1, 2, model)
    require(len(rows) == 1 and rows[0][0] == Q(3, 4),
            "Incorrect synthetic discard accounting")

    for text in (discard, retained, discard + discard,
                 discard + retained + retained,
                 discard + retained.rstrip("\n"),
                 discard + "[0,[0,0],0,0,0,null,null]\n"):
        rejected(read_rows, StringIO(text), 1, 1, 2, model)

    F = math.exp(1.0)
    factor = restoration(Q(1, 2), q, Q(0), F)
    summary = dict(D_reduced=0.75, K_reduced=-0.75,
                   Z=F * 0.75, K=F * -0.75)
    check_summary(summary, rows, factor)
    for key in ("D_reduced", "K_reduced", "Z", "K"):
        bad = dict(summary)
        bad[key] *= 2.0
        rejected(check_summary, bad, rows, factor)
    rejected(restoration, Q(1, 2), q, Q(0), F * 2.0)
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
