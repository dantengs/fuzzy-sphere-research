"""Projected direct SO(3) moments. Import inside a sealed snapshot."""

import hashlib
import json
import math
import os
import platform
from pathlib import Path

import numba
import numpy as np
import scipy
from numba import njit

import states


HERE = Path(__file__).resolve().parent
CFG = json.loads((HERE / "direct.json").read_bytes())
JOBS = tuple(CFG["streams"])

PAIRS = ((0, 3), (1, 2))
ORDERS = ("00", "01", "02", "11", "12", "22")
LAYOUT = (("vac", "phi", "T"), ("J",))


def transitions(n):
    """Directed contact terms and fermionic parity masks.

    Returns
    -------
    masks : int64[:, 4]
        Removal mask, creation mask, parity mask, constant parity.
    weights : float64[:, 2]
        H/(2N-1) and the off-diagonal T action on the pole.
    """
    if not 2 <= n <= 12:
        raise ValueError("supported n=2..12")

    masks, weights = [], []
    for t, modes in enumerate(states.contact(n)):
        q = (3 * (t - n + 1)**2 - n * (n - 1)) / (n * (n - 1))
        for f, left in modes.items():
            for h in (PAIRS if f in PAIRS else (f,)):
                for a, b, u in left:
                    for c, d, v in modes[h]:
                        # c^+_c c^+_d c_b c_a.
                        # Application order is a, b, d, c.
                        flip = parity = offset = 0
                        for bit in (a, b, d, c):
                            parity ^= bit - 1
                            offset ^= flip & (bit - 1)
                            flip ^= bit

                        masks.append((
                            a | b,
                            c | d,
                            parity,
                            bin(offset).count("1") & 1,
                        ))
                        weights.append((
                            (2 * int(h == f) - int(f in PAIRS))
                            * u * v / (2 * n - 1),
                            q * u * v if h != f else 0.,
                        ))

    return np.array(masks, np.int64), np.array(weights, np.float64)


@njit
def pc(x):
    """Population count for nonnegative int64 in the pinned Numba."""
    a = 0
    while x:
        x &= x - 1
        a += 1
    return a


@njit
def locate(x, table, bits, size):
    """Fixed-capacity open addressing. Zero is the empty index."""
    mask = len(table) - 1
    slot = (((x % 1000000007) * 1000000009) >> 10) & mask

    while table[slot]:
        j = table[slot] - 1
        if bits[j] == x:
            return j, size
        slot = (slot + 1) & mask

    if size == len(bits):
        raise ArithmeticError("sparse cap")

    bits[size] = x
    table[slot] = size + 1
    return size, size + 1


@njit
def expand(n, current, masks, weights, cap, slots):
    """Build two powers from one pole without a neutral basis list.

    Scalar table columns are F, CF, C²F, TF, CTF.
    Current table columns are JxF, CJxF, C²JxF.
    C = H/(2N-1) - I.
    """
    table = np.zeros(slots, np.int32)
    bits = np.empty(cap, np.int64)
    v = np.zeros((cap, 3 if current else 5))

    pole = 0
    for j in range(n):
        pole |= 9 << (4 * j)

    size = 0

    if current:
        for j in range(n):
            for swap in (5, 10):
                i, size = locate(
                    pole ^ (swap << (4 * j)), table, bits, size
                )
                v[i, 0] = j - (n - 1) / 2
    else:
        i, size = locate(pole, table, bits, size)
        v[i, 0] = 1.

    for step in range(2):
        stop = size

        for i in range(stop):
            x = bits[i]
            a = v[i, step]
            b = v[i, 3] if step == 1 and not current else 0.

            if a == 0. and b == 0.:
                continue

            v[i, step + 1] -= a
            if step == 1 and not current:
                v[i, 4] -= b

            for r in range(len(masks)):
                rem, add, mask, offset = masks[r]

                if (x & rem) != rem or ((x ^ rem) & add):
                    continue

                sign = 1 - 2 * ((pc(x & mask) + offset) & 1)
                k, size = locate(x ^ rem ^ add, table, bits, size)

                w = sign * weights[r, 0]
                v[k, step + 1] += w * a

                if not current:
                    if step == 0:
                        v[k, 3] += sign * weights[r, 1] * a
                    else:
                        v[k, 4] += w * b

    return bits[:size], v[:size]


def sparse(n, current=False):
    """Unrotated sparse columns in canonical 0123 fermion order."""
    masks, weights = transitions(n)
    transfers = n * (2 * n * n + 1) // 3

    if current:
        cap = 2 * (
            n
            + math.comb(n, 2)**2 * n
            + n * transfers * transfers // 2
        )
    else:
        cap = 1 + transfers + transfers * transfers // 2

    slots = 1 << (2 * cap).bit_length()
    return expand(n, current, masks, weights, cap, slots)


@njit
def encode(n, bits, v, current):
    """Change fermion ordering and single-doublet basis in-place.

    High trits encode doublet occupations.
    Low bits identify the second basis state of each single.
    """
    keys = np.empty(len(bits), np.int64)
    spin = np.empty(len(bits), np.int8)

    for i in range(len(bits)):
        x = bits[i]
        z = block = sign = up = 0

        for j in range(n):
            b = (x >> (4 * j)) & 15
            up += pc(b & 3)

            # 0123 to 0213, then the phase of the |2> single.
            sign ^= int((b & 6) == 6) ^ int((b & 5) == 4)

            block = 9 * block + 3 * pc(b & 5) + pc(b & 10)
            z = (
                4 * z
                + 2 * int((b & 5) == 4)
                + int((b & 10) == 2)
            )

        if abs(up - n) != int(current):
            raise ArithmeticError("charge")

        spin[i] = up - n

        if sign:
            for a in range(v.shape[1]):
                v[i, a] = -v[i, a]

        keys[i] = (block << (2 * n)) | z

    return keys, spin


def kernel(n):
    """Exact relative-angle integrals of 1 and x.

    Index d counts doubly occupied doublets.
    Index h is half the Hamming distance of the singles.
    """
    k = np.zeros((n + 1, n + 1, 2))

    for d in range(n + 1):
        for h in range(n - d + 1):
            a, b = n - d - h + 2, h + 2
            k[d, h, 0] = (
                6
                * math.factorial(a - 1)
                * math.factorial(b - 1)
                / math.factorial(a + b - 1)
            )
            k[d, h, 1] = k[d, h, 0] * (a - b) / (a + b)

    return k


def prepare(n, current=False):
    """Assemble the sorted sparse rotation table for a channel family."""
    bits, v = sparse(n, current)
    keys, spin = encode(n, bits, v, current)
    order = keys.argsort()

    return (
        n,
        current,
        keys[order],
        v[order],
        spin[order],
        kernel(n),
    )


@njit
def contract(n, current, keys, v, spin, k, rows):
    """Contract selected left rows with every matching right peer.

    Each row is returned before the inverse-probability factor.
    Axis 1 contains signed and absolute peer sums.
    """
    out = np.zeros((len(rows), 2, 6 if current else 15))
    low = (1 << (2 * n)) - 1

    for r in range(len(rows)):
        i = rows[r]
        base = keys[i] & ~low
        lo = np.searchsorted(keys, base)
        hi = np.searchsorted(keys, base + low + 1)

        t = base >> (2 * n)
        d = 0
        for _ in range(2 * n):
            d += int(t % 3 == 2)
            t //= 3

        for j in range(lo, hi):
            diff = keys[i] ^ keys[j]
            h = pc(diff)

            if h % 2 or h // 2 + d > n:
                raise ArithmeticError("rotation parity")

            sign = 1 - 2 * (pc(keys[j] & diff) & 1)
            w = sign * k[d, h // 2, 0]
            wx = sign * k[d, h // 2, 1]

            p = 0

            for chan in range(1 if current else 3):
                if current:
                    f = (spin[i] * spin[j] * w + 3 * wx) / 10.
                elif chan == 1:
                    f = 4 * (n + 4)**2 * wx / 5.
                else:
                    f = w

                if chan == 2:
                    first, end = 3, 5
                else:
                    first, end = 0, 3

                for a in range(first, end):
                    for b in range(a, end):
                        term = v[i, a] * f * v[j, b]
                        out[r, 0, p] += term
                        out[r, 1, p] += abs(term)
                        p += 1

    return out


def strata(env):
    """Disjoint exhaustive partition of all stored left rows."""
    v = env[3]

    kind = np.full(len(v), 2, np.int8)
    kind[v[:, 1] != 0] = 1

    if not env[1]:
        kind[v[:, 3] != 0] = 1

    kind[v[:, 0] != 0] = 0

    return tuple(np.flatnonzero(kind == k) for k in range(3))


def proposal(env, rows, eps):
    """Mixture of normalized column squares and a uniform floor."""
    v = env[3]
    p = np.zeros(len(rows))

    for j in range(v.shape[1]):
        a = v[rows, j]**2
        s = a.sum()
        if s:
            p += a / s

    if not len(rows) or p.sum() <= 0:
        raise ArithmeticError("empty sampling level")

    p *= (1 - eps) / p.sum()
    p += eps / len(p)

    np.cumsum(p, out=p)
    p /= p[-1]

    # Match the grid of Generator.random exactly.
    p *= 2.**53
    np.ceil(p, out=p)
    p /= 2.**53

    if (
        not np.isfinite(p).all()
        or p[0] <= 0
        or p[-1] != 1.
        or np.any(np.diff(p) <= 0)
    ):
        raise ArithmeticError("CDF")

    return p


def draw(env, rows, cdf, seed, level, group, count):
    """One independent stratum/group draw set with exact cell masses."""
    n, current, keys = env[:3]

    seq = np.random.SeedSequence([
        seed, n, int(current), level, group
    ])
    rng = np.random.Generator(np.random.PCG64DXSM(seq))

    j = np.searchsorted(cdf, rng.random(count), side="right")
    p = cdf[j] - np.where(j == 0, 0., cdf[j - 1])
    i = rows[j]

    if not (p > 0).all():
        raise ArithmeticError("missing proposal support")

    return keys[i], p, contract(*env, i) / p[:, None, None]


def sample_family(raw, meta, current, cfg, seed):
    """Generate raw records for one family without adaptive sampling."""
    env = prepare(cfg["n"], current)
    prefix = "j" if current else "f"

    core, one, two = strata(env)

    raw[prefix + "0keys"] = env[2][core]
    raw[prefix + "0"] = contract(*env, core)

    meta[prefix] = dict(
        sizes=[len(core), len(one), len(two)],
        completed=[0, 0],
    )

    for level, rows in enumerate((one, two), 1):
        cdf = proposal(env, rows, cfg["uniform_fraction"])
        prefix_l = prefix + str(level)

        def make(group):
            return draw(
                env,
                rows,
                cdf,
                seed,
                level,
                group,
                cfg["draws_per_stratum"],
            )

        names = [prefix_l + s for s in ("keys", "p", "")]

        for g in range(cfg["groups"]):
            for name, x in zip(names, make(g)):
                if g == 0:
                    raw[name] = np.zeros(
                        (cfg["groups"],) + x.shape,
                        dtype=x.dtype,
                    )
                raw[name][g] = x

                if not np.isfinite(x).all():
                    raise ArithmeticError("nonfinite")

            meta[prefix]["completed"][level - 1] += 1

        # Replay is a verification event, never an additional sample.
        for name, x in zip(names, make(0)):
            if raw[name][0].tobytes() != x.tobytes():
                raise ArithmeticError("group replay")

        del cdf

    meta[prefix]["replayed"] = True


def replicas(x):
    """Full estimate followed by all whole-group deletions."""
    total = x.sum(0, keepdims=True)

    return np.concatenate((
        total / len(x),
        (total - x) / (len(x) - 1),
    ))


def stats(x, cfg):
    """Jackknife uncertainty, bias and deletion influence."""
    y = np.asarray(x, float)

    if not np.isfinite(y).all():
        raise ArithmeticError("nonfinite statistic")

    full, drop = y[0], y[1:]
    g = len(drop)

    center = drop[0] if np.all(drop == drop[0]) else drop.mean()
    se = float(np.sqrt((g - 1) * np.mean((drop - center)**2)))
    bias = float((g - 1) * (center - full))

    peak = int(np.argmax(abs(drop - full)))
    shift = float(abs(drop[peak] - full))
    tol = cfg["roundoff"] * max(1., abs(full))

    flags = []

    if shift > cfg["max_delete_se"] * se + tol:
        flags.append("INFLUENCE")

    if abs(bias) > cfg["max_bias_se"] * se + tol:
        flags.append("BIAS")

    return dict(
        value=float(full),
        se=se,
        jack_bias=bias,
        max_delete=shift,
        group=peak,
        delete=drop.tolist(),
        flags=flags,
    )


def moment(raw, prefix, i, cfg):
    """Reduce one signed moment, retaining the cancellation diagnostics."""
    # Reject silently shortened strata even if this reducer is called alone.
    shape = (cfg["groups"], cfg["draws_per_stratum"], 2)
    if any(raw[prefix+level].ndim != 4 or raw[prefix+level].shape[:3] != shape
           for level in ("1", "2")):
        raise ValueError("incomplete stratum")
    core = raw[prefix + "0"][:, :, i]

    a, b = [
        raw[prefix + level][:, :, :, i]
        for level in ("1", "2")
    ]

    total = core.sum(0) + a.mean(1) + b.mean(1)
    r = replicas(total)

    x = stats(r[:, 0], cfg)
    x["abs_peers"] = float(r[0, 1])

    if r[0, 1] <= 0 or np.min(r[:, 1]) <= 0:
        x["flags"].append("NO_MASS")
        return r[:, 0], x

    sign = stats(r[:, 0] / r[:, 1], cfg)
    x["sign"] = sign

    shares = total[:, 1] / total[:, 1].sum()

    x["effective_groups"] = float(1 / (shares @ shares))
    x["max_group_share"] = float(max(shares))
    x["max_draw_share"] = float(
        max(a[:, :, 1].max(), b[:, :, 1].max())
        / a.shape[1] / total[:, 1].sum()
    )
    x["negative_mass_fraction"] = float((1 - sign["value"]) / 2)

    if (
        x["effective_groups"] < cfg["min_group_fraction"] * len(total)
        or x["max_group_share"] > cfg["max_group_share"]
        or x["max_draw_share"] > cfg["max_draw_share"]
    ):
        x["flags"].append("CONCENTRATION")

    if sign["flags"] or any(
        abs(t["value"]) <= cfg["min_snr"] * t["se"]
        for t in (x, sign)
    ):
        x["flags"].append("SIGN_OR_SNR")

    return r[:, 0], x


def ritz(m, depth, unit, cut):
    """Hankel Ritz system with signed squared residuals."""
    ij = np.add.outer(np.arange(depth), np.arange(depth))

    gram = m[ij]
    ins = m[ij + 1]

    if min(gram.diagonal()) <= 0:
        return 0, [], None, None

    scale = np.sqrt(gram.diagonal())
    val, vec = np.linalg.eigh(gram / np.outer(scale, scale))

    rank = int(sum(val > cut * val[-1]))

    if rank != depth:
        return rank, val.tolist(), None, None

    w = vec / scale[:, None] / np.sqrt(val)
    h = w.T @ ins @ w

    e, axes = np.linalg.eigh((h + h.T) / 2)
    u = w @ axes

    rr = m[ij + 2]

    res2 = np.array([
        unit**2 * (c @ (rr - 2 * t * ins + t * t * gram) @ c)
        for t, c in zip(e, u.T)
    ])

    return rank, val.tolist(), unit * (1 + e), res2


def analyse(raw, cfg=CFG):
    """Repeat the complete nonlinear calculation for every group deletion."""
    moments, roots, estimates, tables = {}, {}, {}, {}
    spectra = {}
    groups = cfg["groups"]
    draws = cfg["draws_per_stratum"]
    unit = 2 * cfg["n"] - 1

    if groups < 2 or draws < 1:
        raise ValueError("invalid sample design")

    expected = set()

    for current, prefix in enumerate(("f", "j")):
        width = 6 if current else 15
        ncore = 2 * (cfg["n"] - cfg["n"] % 2) if current else 1

        for level in range(3):
            tag = prefix + str(level)
            shape = (groups, draws) if level else (ncore,)
            expected.update((tag, tag + "keys"))

            x = raw[tag]
            keys = raw[tag + "keys"]

            if (
                x.shape != shape + (2, width)
                or x.dtype != np.dtype(np.float64)
                or keys.shape != shape
                or keys.dtype != np.dtype(np.int64)
                or not np.isfinite(x).all()
                or np.any(keys < 0)
                or np.any(keys >= 3**(2 * cfg["n"]) * 2**(2 * cfg["n"]))
                or np.any(x[..., 1, :] < 0)
                or np.any(
                    np.abs(x[..., 0, :])
                    > x[..., 1, :] + cfg["roundoff"]
                    * np.maximum(1., x[..., 1, :])
                )
            ):
                raise ValueError("invalid raw records")

            if level:
                expected.add(tag + "p")
                p = raw[tag + "p"]

                if (
                    p.shape != shape
                    or p.dtype != np.dtype(np.float64)
                    or not np.isfinite(p).all()
                    or np.any(p <= 0.)
                    or np.any(p > 1.)
                ):
                    raise ValueError("invalid sampled masses")
            elif len(np.unique(keys)) != ncore:
                raise ValueError("duplicate core key")

    if set(raw) != expected:
        raise ValueError("raw schema")

    def constant(value):
        """A core-only value has no stochastic deletion uncertainty."""
        value = float(value)

        if not math.isfinite(value):
            raise ArithmeticError("nonfinite core")

        return dict(
            value=value,
            se=0.,
            jack_bias=0.,
            max_delete=0.,
            group=0,
            delete=[value] * groups,
            flags=[],
        )

    def summarize(values, sampled):
        values = np.asarray(values, dtype=np.float64)

        if values.shape != (groups + 1,):
            raise ValueError("deletion count")

        if sampled:
            return stats(values, cfg)

        if not np.all(values == values[0]):
            raise ArithmeticError("core-only deletion drift")

        return constant(values[0])

    def add_flags(dest, origin, source):
        dest.extend(origin + "/" + flag for flag in source["flags"])

    for current, names in enumerate(LAYOUT):
        prefix = "fj"[current]
        offset = 0

        for name in names:
            short = name == "T"
            order = ("00", "01", "11") if short else ORDERS
            data, report = {}, {}

            for key in order:
                values, item = moment(raw, prefix, offset, cfg)
                sampled = short or key not in ("00", "01", "02")

                if not sampled:
                    # All peers for the left seed are in the exact core.
                    if any(
                        np.any(raw[prefix + level][..., offset] != 0.)
                        for level in ("1", "2")
                    ):
                        raise ArithmeticError("core leakage")

                    core = raw[prefix + "0"][:, :, offset].sum(axis=0)
                    values = np.full(groups + 1, core[0], dtype=float)

                    item = constant(core[0])
                    item["abs_peers"] = float(core[1])
                    item["effective_groups"] = float(groups)
                    item["max_group_share"] = 1. / groups
                    item["max_draw_share"] = 0.

                    if core[1] <= 0.:
                        item["flags"].append("NO_MASS")
                    else:
                        ratio = float(core[0] / core[1])
                        item["sign"] = constant(ratio)
                        item["negative_mass_fraction"] = (1. - ratio) / 2.

                        if core[0] == 0. or ratio == 0.:
                            item["flags"].append("SIGN_OR_SNR")

                item["sampled"] = sampled

                if "sign" in item:
                    z = item["sign"]
                    zvals = np.asarray([z["value"]] + z["delete"])
                    item["negative_mass"] = summarize(
                        (1. - zvals) / 2., sampled
                    )

                data[key] = values
                report[key] = item
                offset += 1

            if not short:
                check = stats(data["11"] - data["02"], cfg)
                tolerance = cfg["roundoff"] * max(
                    1., abs(data["11"][0]), abs(data["02"][0])
                )
                check["tolerance"] = float(tolerance)
                check["limit"] = float(
                    cfg["max_check_se"] * check["se"] + tolerance
                )

                if abs(check["value"]) > check["limit"]:
                    check["flags"].append("INSERTION_IDENTITY")

                report["11_minus_02"] = check

            moments[name] = report

            sequence = (
                ("00", "01", "11")
                if short
                else ("00", "01", "02", "12", "22")
            )

            hankel = np.column_stack([data[k] for k in sequence])

            if (
                hankel.shape != (groups + 1, len(sequence))
                or not np.isfinite(hankel).all()
            ):
                raise ArithmeticError("invalid Hankel moments")

            for depth in range(1, cfg["depth"][name] + 1):
                label = name + str(depth)
                sampled = short or depth > 1
                used = sequence[:2 * depth + 1]

                if len(used) != 2 * depth + 1:
                    raise ValueError("unsupported Krylov depth")

                flags = []

                for key in used:
                    add_flags(flags, key, report[key])

                if depth > 1:
                    add_flags(flags, "11", report["11"])
                    add_flags(
                        flags, "11_minus_02", report["11_minus_02"]
                    )

                results = [
                    ritz(row, depth, unit, cfg["rank_cut"])
                    for row in hankel
                ]

                ranks = [int(row[0]) for row in results]
                metric = [row[1] for row in results]
                invalid_diag = [
                    bool(np.any(row[:2 * depth:2] <= 0.))
                    for row in hankel
                ]

                if any(
                    not np.isfinite(np.asarray(eig)).all()
                    for eig in metric
                ):
                    raise ArithmeticError("nonfinite metric")

                available = all(rank == depth for rank in ranks)

                if not available:
                    flags.append("RANK_LOSS")

                if any(invalid_diag):
                    flags.append("NONPOSITIVE_METRIC_DIAGONAL")

                tables[label] = dict(
                    depth=depth,
                    channel=name,
                    sampled=sampled,
                    order=list(used),
                    ranks=ranks,
                    metric=metric,
                    invalid_diagonal=invalid_diag,
                    available=available,
                    flags=sorted(set(flags)),
                    full_and_delete=hankel[:, :2 * depth + 1].tolist(),
                )

                roots[label] = []

                if not available:
                    continue

                energy = np.stack([row[2] for row in results])
                residual2 = np.stack([row[3] for row in results])

                if (
                    energy.shape != (groups + 1, depth)
                    or residual2.shape != energy.shape
                    or not np.isfinite(energy).all()
                    or not np.isfinite(residual2).all()
                ):
                    raise ArithmeticError("nonfinite Ritz result")

                spectra[label] = energy

                for index in range(depth):
                    e = summarize(energy[:, index], sampled)
                    r2 = summarize(residual2[:, index], sampled)
                    root_flags = list(flags)

                    add_flags(root_flags, "energy", e)
                    add_flags(root_flags, "residual2", r2)

                    negative = residual2[:, index] < 0.
                    residual = None

                    if np.any(negative):
                        root_flags.append("NEGATIVE_RESIDUAL2")
                    else:
                        residual = summarize(
                            np.sqrt(residual2[:, index]), sampled
                        )
                        add_flags(root_flags, "residual", residual)

                    roots[label].append(dict(
                        index=index,
                        energy=e,
                        residual2=r2,
                        residual=residual,
                        negative_full=bool(negative[0]),
                        negative_groups=np.flatnonzero(
                            negative[1:]
                        ).tolist(),
                        flags=sorted(set(root_flags)),
                    ))

        if offset != (6 if current else 15):
            raise ArithmeticError("moment layout")

    def estimate(label, source, index, base, primary):
        """Energy or paired same-depth difference, including all gates."""
        required = [(source, index)]

        if base is not None:
            required.append((base, 0))

        sampled = any(tables[k]["sampled"] for k, _ in required)
        flags = []
        missing = False

        for key, j in required:
            origin = key + "[" + str(j) + "]"

            if key not in spectra or j >= len(roots[key]):
                missing = True
                add_flags(flags, origin, tables[key])
                flags.append(origin + "/MISSING")
            else:
                add_flags(flags, origin, roots[key][j])

        row = dict(
            primary=primary,
            source=source,
            root=index,
            vacuum=base,
            sampled=sampled,
            kind=("ordered_scalar_ritz_separation" if label == "S2"
                  else "energy" if base is None else "trial_gap"),
            replication_checked=False,
        )

        if missing:
            row.update(
                status="MISSING",
                flags=sorted(set(flags)),
            )
            estimates[label] = row
            return

        values = spectra[source][:, index].copy()

        if base is not None:
            values -= spectra[base][:, 0]

        result = summarize(values, sampled)
        add_flags(flags, "estimate", result)

        if base is not None:
            if result["value"] <= 0.:
                flags.append("NONPOSITIVE_GAP")

            if result["value"] <= cfg["min_snr"] * result["se"]:
                flags.append("GAP_SNR")

        # A sampled zero empirical SE is not independent evidence that
        # all stochastic uncertainty has vanished.
        if sampled and result["se"] == 0.:
            flags.append("NO_STOCHASTIC_VARIATION")

        row.update(result)
        row["flags"] = sorted(set(flags))
        row["status"] = "UNRESOLVED" if flags else "TRIAL_ONLY"

        estimates[label] = row

    for depth in (1, 2):
        suffix = str(depth)
        base = "vac" + suffix

        estimate(base, base, 0, None, depth == 2)

        for name in ("J", "phi"):
            label = name + suffix
            estimate(label, label, 0, base, depth == 2)

    estimate("S2", "vac2", 1, "vac2", True)
    estimate("T1", "T1", 0, "vac1", True)

    return dict(
        schema=cfg["schema"],
        scope="single_stream",
        groups=groups,
        unit=unit,
        primary=["vac2", "J2", "phi2", "S2", "T1"],
        moments=moments,
        tables=tables,
        roots=roots,
        estimates=estimates,
    )


def sha(path):
    """Streaming SHA-256 for a frozen source or raw archive."""
    digest = hashlib.sha256()

    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)

    return digest.hexdigest()


def compare(main, repeat=None, cfg=CFG):
    """Compare completed independent streams without pooling or selection.

    Inputs are decoded summary.json objects, or a mapping containing
    dmain and drep. Archive and receipt verification remain independent
    responsibilities of the sealed dispatcher and raw-data auditor.
    """
    if repeat is None:
        if set(main) != {"dmain", "drep"}:
            raise ValueError("comparison streams")
        main, repeat = main["dmain"], main["drep"]

    jobs = ("dmain", "drep")
    records = (main, repeat)
    expected_versions = ["3.9.25", "2.0.2", "1.13.1", "0.60.0"]

    for label, record in zip(jobs, records):
        if (
            record["status"] != "COMPLETE"
            or record["label"] != label
            or record["seed"] != cfg["streams"][label]
            or record["config"] != cfg
            or record["versions"] != expected_versions
            or record["analysis"]["schema"] != cfg["schema"]
            or record["analysis"]["groups"] != cfg["groups"]
            or record["analysis"]["scope"] != "single_stream"
            or record["raw"]["file"] != "raw.npz"
            or len(record["raw"]["sha256"]) != 64
        ):
            raise ValueError("incompatible stream")

        for prefix in ("f", "j"):
            obj = record[prefix]

            if (
                obj["completed"] != [cfg["groups"]] * 2
                or obj["replayed"] is not True
                or len(obj["sizes"]) != 3
                or min(obj["sizes"]) <= 0
            ):
                raise ValueError("incomplete stream")

    if (
        main["seed"] == repeat["seed"]
        or main["raw"]["sha256"] == repeat["raw"]["sha256"]
        or main["sources"] != repeat["sources"]
        or main["rng"] != repeat["rng"]
        or main["raw"]["arrays"] != repeat["raw"]["arrays"]
        or any(
            main[k]["sizes"] != repeat[k]["sizes"]
            for k in ("f", "j")
        )
    ):
        raise ValueError("stream identity or snapshot mismatch")

    left = main["analysis"]
    right = repeat["analysis"]
    prescribed = ("vac2", "J2", "phi2", "S2", "T1")
    labels = prescribed + ("vac1", "J1", "phi1")

    if (
        set(left["estimates"]) != set(labels)
        or set(right["estimates"]) != set(labels)
        or left["primary"] != list(prescribed)
        or right["primary"] != list(prescribed)
    ):
        raise ValueError("estimate layout")

    comparisons = {}

    for label in labels:
        a = left["estimates"][label]
        b = right["estimates"][label]

        if any(
            a[k] != b[k]
            for k in (
                "primary", "source", "root", "vacuum", "sampled", "kind"
            )
        ):
            raise ValueError("estimate definitions")

        flags = [
            job + "/" + flag
            for job, obj in zip(jobs, (a, b))
            for flag in obj["flags"]
        ]

        item = dict(
            primary=label in prescribed,
            kind=a["kind"],
            sampled=a["sampled"],
            dmain=a,
            drep=b,
            replication_checked=False,
            stochastic_replication=False,
        )

        if a["status"] == "MISSING" or b["status"] == "MISSING":
            item.update(
                status="MISSING",
                flags=sorted(set(flags + ["MISSING"])),
            )
            comparisons[label] = item
            continue

        for job, obj in zip(jobs, (a, b)):
            if (
                obj["status"] not in ("UNRESOLVED", "TRIAL_ONLY")
                or len(obj["delete"]) != cfg["groups"]
                or obj["se"] < 0.
                or not np.isfinite(
                    [obj["value"], obj["se"]] + obj["delete"]
                ).all()
            ):
                raise ValueError("invalid stream statistic")

            if obj["status"] == "UNRESOLVED":
                flags.append(job + "/UNRESOLVED")

        delta = float(a["value"] - b["value"])
        combined = math.hypot(a["se"], b["se"])
        tol = cfg["roundoff"] * max(
            1., abs(a["value"]), abs(b["value"])
        )

        if a["sampled"]:
            limit = cfg["max_replica_se"] * combined + tol
            evidence = all(obj["se"] > 0. and len(set(obj["delete"])) > 1
                           for obj in (a, b))

            if not evidence:
                flags.append("NO_STOCHASTIC_VARIATION")

            if abs(delta) > limit:
                flags.append("REPLICA_DISCREPANCY")

            item["stochastic_replication"] = bool(evidence)
        else:
            limit = tol

            if combined != 0.:
                raise ArithmeticError("nonzero deterministic SE")

            if abs(delta) > limit:
                flags.append("CORE_DISCREPANCY")

        item.update(
            difference=delta,
            combined_se=combined,
            roundoff=float(tol),
            limit=float(limit),
            discrepancy_se=(
                float(abs(delta) / combined) if combined > 0. else None
            ),
            replication_checked=True,
            flags=sorted(set(flags)),
            status="UNRESOLVED" if flags else "TRIAL_ONLY",
        )

        comparisons[label] = item

    return dict(
        schema=cfg["schema"],
        scope="independent_stream_comparison",
        primary=list(prescribed),
        sources=main["sources"],
        raw_sha256={
            label: record["raw"]["sha256"]
            for label, record in zip(jobs, records)
        },
        seeds=dict(cfg["streams"]),
        pooled=False,
        estimates=comparisons,
        interpretation="fixed_trial_subspaces_only",
    )


def aggregate(records, cfg=CFG):
    """Aggregate the two frozen jobs without choosing a preferred stream."""
    return compare(records, cfg=cfg)


def run(label, out):
    """Run one frozen job inside the dispatcher's isolated sealed worker.

    The dispatcher supplies a fresh, nonexistent output directory and
    establishes the thread environment before importing this module.
    """
    if label not in JOBS:
        raise ValueError("unknown direct job")

    out = Path(out)
    if not out.is_dir() or any(out.iterdir()):
        raise ValueError("worker output must be an empty directory")

    raw = {}
    meta = dict(
        schema=CFG["schema"],
        label=label,
        seed=CFG["streams"][label],
        config=CFG,
        status="STARTED",
    )

    try:
        meta["versions"] = [
            platform.python_version(),
            np.__version__,
            scipy.__version__,
            numba.__version__,
        ]

        meta["threads"] = {
            key: os.getenv(key)
            for key in (
                "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS",
                "NUMBA_NUM_THREADS",
                "SLURM_CPUS_PER_TASK",
            )
        }

        if (
            any(
                meta["threads"][key] != "1"
                for key in (
                    "OMP_NUM_THREADS",
                    "OPENBLAS_NUM_THREADS",
                    "MKL_NUM_THREADS",
                    "NUMBA_NUM_THREADS",
                )
            )
            or numba.get_num_threads() != 1
            or CFG != {
                "schema": "so3-direct/1",
                "problem": "N12-contact-g1-projected-shell",
                "n": 12,
                "g": 1,
                "streams": {
                    "dmain": 4122127301,
                    "drep": 4122127302
                },
                "groups": 64,
                "draws_per_stratum": 1536,
                "uniform_fraction": 0.02,
                "rank_cut": 1e-9,
                "depth": {
                    "vac": 2,
                    "J": 2,
                    "phi": 2,
                    "T": 1
                },
                "min_snr": 5,
                "min_group_fraction": 0.5,
                "max_group_share": 0.1,
                "max_draw_share": 0.02,
                "max_delete_se": 0.5,
                "max_bias_se": 0.5,
                "max_check_se": 5,
                "max_replica_se": 4,
                "roundoff": 1e-10
            }
            or CFG["schema"] != "so3-direct/1"
            or CFG["streams"] != {
                "dmain": 4122127301,
                "drep": 4122127302,
            }
            or CFG["groups"] != 64
            or CFG["draws_per_stratum"] != 1536
            or CFG["depth"] != {
                "vac": 2, "J": 2, "phi": 2, "T": 1
            }
            or CFG["uniform_fraction"] != 0.02
            or CFG["rank_cut"] != 1.e-9
            or json.loads((HERE / "direct.json").read_bytes()) != CFG
        ):
            raise ValueError("direct protocol or thread settings")

        if (
            meta["versions"] != [
                "3.9.25", "2.0.2", "1.13.1", "0.60.0"
            ]
            or any(t not in (None, "1") for t in meta["threads"].values())
            or (CFG["n"], CFG["g"]) != (12, 1)
            or len(set(CFG["streams"].values())) != 2
        ):
            raise ValueError("frozen inputs")

        paths = (
            Path(__file__),
            HERE / "direct.json",
            Path(states.__file__),
        )

        meta["sources"] = {p.name: sha(p) for p in paths}
        meta["rng"] = dict(
            generator="PCG64DXSM",
            key=["seed", "n", "current", "level", "group"],
        )

        for current in (False, True):
            sample_family(raw, meta, current, CFG, meta["seed"])

        if any(
            not np.isfinite(x).all() or x.dtype.hasobject
            for x in raw.values()
        ):
            raise ArithmeticError("bad raw")

        path = out / "raw.npz"
        np.savez_compressed(path, **raw)

        meta["raw"] = dict(
            file=path.name,
            sha256=sha(path),
            arrays={
                k: [list(x.shape), x.dtype.str]
                for k, x in raw.items()
            },
        )

        meta["analysis"] = analyse(raw)

        if meta["sources"] != {p.name: sha(p) for p in paths}:
            raise ValueError("source drift")

        meta["status"] = "COMPLETE"

        (out / "summary.json").write_text(
            json.dumps(meta, allow_nan=False) + "\n",
            encoding="utf8",
        )

    except BaseException as exc:
        meta.pop("analysis", None)
        meta.update(status="FAILED", error=type(exc).__name__)

        (out / "failure.json").write_text(
            json.dumps(meta, allow_nan=False) + "\n",
            encoding="utf8",
        )

        if raw and "raw" not in meta:
            np.savez_compressed(out / "partial.npz", **raw)

        raise
