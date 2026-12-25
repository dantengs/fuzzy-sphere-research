"""Private no-draw pack reconstruction and deterministic synthetic probes."""
import hashlib
import math
import struct
import sys

import numpy as np

from audit import check_rate, product
from driver import TRIALS, encode, require

def words(bitgen):
    state = bitgen.state
    s, inc = state["state"]["state"], state["state"]["inc"]
    high, low = divmod(s, 1 << 64)
    ih, il = divmod(inc, 1 << 64)
    return high, low, ih, il, state["has_uint32"], state["uinteger"]


def pack_lines(sector, models):
    def floats(xs):
        return " ".join(struct.pack(">d", x).hex() for x in xs)

    stream = 301 if sector == "boundary" else 401
    lines = [("pack_header", line) for line in (
        "ISING-MC-STANDALONE-1", sector + " pilot", "3.9.25 2.0.2",
        sys.version.encode("ascii").hex(), f"{stream} 64 512 20",
        floats((0.5, 0.025, 3.160, 9.5, 2.0)))]
    for slot, name in enumerate(TRIALS[sector]):
        trial = slot if sector == "boundary" else 2
        H, t, q, b = models[name]
        a, R = check_rate(H, q, b)
        state = words(np.random.PCG64([20261221, stream, trial]))
        state_line = " ".join([f"{x:016x}" for x in state[:4]] +
                              [str(x) for x in state[4:]])
        lines.append(("pack_header", f"20261221 {stream} {trial} {b}"))
        lines.append(("pack_state", state_line))
        for row in ((q, a, math.exp(0.5 * (q - a))), sum(H, []), t,
                    sum(R, []), product(H, t)):
            lines.append(("pack_model", floats(row)))
    body = "".join(line + "\n" for _, line in lines).encode()
    lines.append(("pack_checksum", "sha256 " + hashlib.sha256(body).hexdigest()))
    return lines


def bits(x):
    return int.from_bytes(struct.pack(">d", x), "big")


def synthetic():
    commands, expected = [], []

    def operation(command, value, category):
        commands.append(command)
        expected.append((category, " ".join(map(str, (value, *words(bitgen))))))

    for cached, initial in ((0, 0), (1, 0), (1, 0xffffffff)):
        # Only synthetic streams. A zero cached word forces rejection at high=3.
        bitgen = np.random.PCG64([0x51A, initial, cached])
        bitgen.state = dict(bitgen.state, has_uint32=cached, uinteger=initial)
        rng = np.random.Generator(bitgen)
        operation("I " + " ".join(map(str, words(bitgen))), 0, "word")
        operation("L 3", int(rng.integers(3)), "label")
        for _ in range(8):
            operation("V", int(rng.integers(1 << 32, dtype=np.uint32)), "word")
            operation("W", int(bitgen.random_raw()), "word")
            operation("F", bits(rng.random()), "uniform")
            operation("L 2", int(rng.integers(2)), "label")
            operation("V", int(rng.integers(1 << 32, dtype=np.uint32)), "word")
        for lam in (.125, .5, .8125, 1.5, 9.5, 10., 16.25):
            # Verify NumPy vector-call equivalence independently of C++.
            check = np.random.Generator(np.random.PCG64(0))
            check.bit_generator.state = bitgen.state
            orders = check.poisson(lam, size=20).tolist()
            for item in orders:
                current = int(rng.poisson(lam))
                require(current == item)
                operation("P " + str(bits(lam)), current, "poisson")
            require(words(bitgen) == words(check.bit_generator))
            operation("L 3", int(rng.integers(3)), "label")

    tiny, largest = math.ulp(0.), sys.float_info.max
    numbers = [0., -0., tiny, sys.float_info.min, 1e-5, 1e-4, 1., math.pi,
               1e15, 1e16, largest, math.inf, -math.inf, math.nan]
    for value in numbers:
        values = (value, -value, math.nextafter(value, 0.), math.nextafter(value, math.inf))
        for x in values:
            commands.append("N " + str(bits(x)))
            expected.append(("format", repr(x) if math.isfinite(x) else "reject"))
    sums = [[], [-0.], [tiny, tiny], [1., 2.**-53, tiny],
            [1.e100, 1., -1.e100], [-1., -(2.**-53), -tiny],
            [math.ldexp((-1.)**i * (i % 13 + 1), i % 43 - 21) for i in range(512)],
            [largest, largest], [math.nan], [-math.inf]]
    for case in sums:
        commands.append("S " + str(len(case)) + " " + " ".join(str(bits(x)) for x in case))
        try:
            value = math.fsum(case)
            result = str(bits(value)) if math.isfinite(value) else "reject"
        except OverflowError:
            result = "reject"
        expected.append(("sum", result))

    for kind in range(3):
        for n in (3, 4):
            groups = n - 1
            paired = groups * n / 4.
            first = [-64, [1] + [0] * 19, 1, 0, groups - 1, paired, paired]
            halves = [None, None] if kind == 0 and n == 3 else [0, -int(kind == 0)]
            moments = [4. * groups, -2. * groups] if kind == 2 else [None, None]
            second = [-63, [0] * 19 + [-int(kind == 0)], *halves, 0, *moments]
            for row in (first, second):
                expected.append(("partial", encode(row).rstrip("\n")))
    return str(len(commands)) + "\n" + "\n".join(commands) + "\n", expected


def mismatch(raw, lines):
    actual = raw.splitlines(keepends=True)
    for i, (category, wanted) in enumerate(lines):
        if i >= len(actual) or actual[i] != (wanted + "\n").encode():
            return category
    return "evidence" if len(actual) != len(lines) else None
