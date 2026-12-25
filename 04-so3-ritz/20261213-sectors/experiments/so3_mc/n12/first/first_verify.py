"""first_verify.py — deterministic, independent first-layer audit.

Blind development. No MC, ED, eigenstates, prior outcomes or solver
implementation were consulted. No tests or numerical runs were performed.
Git inspection was restricted. Branch verification rests with the dispatcher.

No algebraic blocker was identified for N=3,4,12. In each requested
bilinear the left column is a seed, its first C image, or TF. Every
omitted left determinant therefore contributes zero. All compatible
right determinants remain necessary. Hermiticity and covariance give
K11=K02 after summation, independently of this support argument.

This implementation does not share direct.prepare. It reconstructs
the two sparse layers using spectator occupations for CAR signs.
The first-step addition order is preserved because the frozen support
definition distinguishes exact floating-point zeros. Angular integrals,
peer reductions and the generalized roots use independent algorithms.

Freeze this source and direct.json before dispatch. The dispatcher owns
source authentication, isolation, execution order and failure retention.
A successful audit concerns finite-precision trial-space quantities only.
There is no MC inference, omitted-moment estimate or spectral certificate.
"""

import hashlib
import itertools
import json
import math
import os
import sys
import zipfile
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import numba
import numpy as np
import scipy
from numba import njit


LABELS = {"first3": 3, "first4": 4, "first12": 12}
CUT = 1.e-9
TOL = 1.e-10
PEER_ATOL = 1.e-14

# Finite comparisons use TOL * max(1, abs(reference)).
# Individual peers additionally use PEER_ATOL + TOL * reference mass.
# Indices, partitions, ranks and serialized signed fsum values are exact.
LEFT = (0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 3, 3)
RIGHT = (0, 1, 2, 1, 2, 5, 6, 7, 6, 7, 3, 4)

CHECKS = sorted((
    "angular_integrals",
    "archive_schema",
    "car_sparse_layers",
    "compensated_all_right_peers",
    "digest_binding",
    "insertion_identity",
    "integer_packing",
    "ordered_analytic_roots",
    "projected_seed_norms",
    "rank_policy",
    "same_depth_offsets",
    "sector_charges",
    "signed_absolute_rows",
    "signed_fsum",
    "stratum_partition",
    "summary_schema",
))


def _require(ok, name):
    if not ok:
        raise ValueError(name)


def _fields(obj, names):
    _require(type(obj) is dict and set(obj) == set(names), "object schema")


def _unique(pairs):
    obj = dict(pairs)
    _require(len(obj) == len(pairs), "duplicate JSON key")
    return obj


def _constant(_):
    raise ValueError("nonfinite JSON constant")


def _decode(data):
    return json.loads(
        data.decode("utf8"), object_pairs_hook=_unique,
        parse_constant=_constant,
    )


def _sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _close(x, y):
    _require(
        math.isfinite(x) and math.isfinite(y)
        and abs(x - y) <= TOL * max(1., abs(y)),
        "finite comparison",
    )


def _runtime():
    _require(
        sys.version_info[:3] == (3, 9, 25)
        and np.__version__ == "2.0.2"
        and scipy.__version__ == "1.13.1"
        and numba.__version__ == "0.60.0",
        "runtime versions",
    )
    variables = (
        "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
    )
    _require(
        all(os.getenv(k) == "1" for k in variables)
        and os.getenv("SLURM_CPUS_PER_TASK", "1") == "1"
        and numba.get_num_threads() == 1,
        "thread settings",
    )
    cfg = _decode(Path(__file__).with_name("direct.json").read_bytes())
    _require(
        cfg["schema"] == "so3-direct/1"
        and (cfg["n"], cfg["g"]) == (12, 1)
        and cfg["depth"] == {"vac": 2, "J": 2, "phi": 2, "T": 1}
        and cfg["rank_cut"] == CUT
        and cfg["roundoff"] == TOL,
        "fixed model",
    )


def _contacts(n):
    """Build directed pair replacements from normalized orbital weights.

    After removing both particles, the common spectator determinant
    determines both CAR phases. Each ordered pair contributes its
    interval parity and one inversion if its first mode is larger.
    """
    special = ((0, 3), (1, 2))
    rules, coefficients = [], []
    for t in range(2 * n - 1):
        orbitals = []
        for i in range(n):
            j = t - i
            if 0 <= j < n:
                u = math.sqrt(
                    math.comb(n - 1, i) * math.comb(n - 1, j)
                    / math.comb(2 * n - 2, t)
                )
                orbitals.append((i, j, u))

        q = (3 * (t - n + 1)**2 - n * (n - 1)) / (n * (n - 1))
        for f in itertools.combinations(range(4), 2):
            for h in (special if f in special else (f,)):
                coupling = 2 * int(f == h) - int(f in special)
                for left, right in itertools.product(orbitals, repeat=2):
                    i, j, u = left
                    k, l, v = right
                    a, b = 1 << (4*i + f[0]), 1 << (4*j + f[1])
                    c, d = 1 << (4*k + h[0]), 1 << (4*l + h[1])
                    rules.append((
                        a | b, c | d, abs(a-b) ^ abs(c-d),
                        int(a > b) ^ int(c > d),
                    ))
                    coefficients.append((
                        coupling * u * v / (2*n - 1),
                        q * u * v if f != h else 0.,
                    ))
    return np.asarray(rules, np.int64), np.asarray(coefficients, np.float64)


@njit
def _pop(x):
    count = 0
    while x:
        count += 1
        x &= x - 1
    return count


@njit
def _insert(x, bits, heads, links, used):
    # Separate chaining keeps storage bounded without a Python hash map.
    bucket = x % len(heads)
    i = heads[bucket]
    while i >= 0:
        if bits[i] == x:
            return i
        i = links[i]
    if used >= len(bits):
        raise ArithmeticError("sparse capacity")
    bits[used] = x
    links[used] = heads[bucket]
    heads[bucket] = used
    return used


@njit
def _layers(n, current, capacity, rules, coeff):
    bits = np.empty(capacity, np.int64)
    heads = np.full(2 * capacity + 1, -1, np.int32)
    links = np.empty(capacity, np.int32)
    v = np.zeros((capacity, 3 if current else 5))
    pole = ((1 << (4*n)) - 1) // 15 * 9
    used = 0

    # Keep the structural zero at the central orbital for odd N.
    for s in range(2*n if current else 1):
        x = pole
        if current:
            x ^= 5 << (4 * (s // 2) + s % 2)
        i = _insert(x, bits, heads, links, used)
        if i != used:
            raise ArithmeticError("seed collision")
        v[i, 0] = s // 2 - (n - 1) / 2 if current else 1.
        used += 1

    for step in range(2):
        stop = used
        for i in range(stop):
            a = v[i, step]
            b = v[i, 3] if not current and step == 1 else 0.
            if a == 0. and b == 0.:
                continue

            x = bits[i]
            v[i, step + 1] -= a
            if not current and step == 1:
                v[i, 4] -= b

            for r in range(len(rules)):
                remove, create, interval, inverted = rules[r]
                if x & remove != remove:
                    continue
                spectator = x ^ remove
                if spectator & create:
                    continue
                y = spectator | create
                j = _insert(y, bits, heads, links, used)
                if j == used:
                    used += 1

                odd = (_pop(spectator & interval) + inverted) & 1
                sign = 1 - 2 * odd
                w = sign * coeff[r, 0]
                v[j, step + 1] += w * a
                if not current:
                    if step == 0:
                        v[j, 3] += sign * coeff[r, 1] * a
                    else:
                        v[j, 4] += w * b

    return bits[:used], v[:used]


@njit
def _pack(n, current, bits, v):
    """Pack keys and independently absorb the separable rotation phase.

    For low-word populations pL,pR and distance 2h, the number of
    right-only ones is h+(pR-pL)/2. Equal parity allows its sign to
    factor into (-1)^h and two determinant-local floor(p/2) phases.
    """
    tag = np.empty((len(bits), 2), np.int8)
    for i in range(len(bits)):
        x = bits[i]
        base = low = phase = doubles = 0
        total = even = up = momentum = 0
        for j in range(n):
            digit = (x >> (4*j)) & 15
            a = digit & 1
            b = (digit >> 1) & 1
            c = (digit >> 2) & 1
            d = (digit >> 3) & 1
            size = a + b + c + d
            total += size
            momentum += j * size
            even += a + c
            up += a + b
            doubles += a*c + b*d

            z0, z1 = c * (1-a), b * (1-d)
            base = 9 * base + 3 * (a+c) + b+d
            low = 4 * low + 2*z0 + z1
            phase += b*c + z0

        if (total != 2*n or even != n or momentum != n*(n-1)
                or abs(up-n) != int(current)):
            raise ArithmeticError("sector")

        tag[i, 0] = doubles
        tag[i, 1] = up - n
        if (phase + _pop(low) // 2) & 1:
            for k in range(v.shape[1]):
                v[i, k] = -v[i, k]
        bits[i] = (base << (2*n)) | low
    return tag


def _basis(n, current, rules, coeff):
    # Bounds include stored zero rows and the full second frontier.
    transfers = n * (2*n*n + 1) // 3
    if current:
        cap = 2 * (
            n + n * math.comb(n, 2)**2 + n * transfers**2 // 2
        )
    else:
        cap = 1 + transfers + transfers**2 // 2

    limit = 3**(2*n) * 2**(2*n)
    _require(
        4*n < 63 and limit < 1 << 63 and 2*cap + 1 < 1 << 31,
        "integer capacity",
    )
    bits, v = _layers(n, current, cap, rules, coeff)
    tag = _pack(n, current, bits, v)
    order = np.argsort(bits)
    keys = bits[order]
    _require(
        len(keys) > 0 and keys[0] >= 0 and keys[-1] < limit
        and np.all(keys[1:] > keys[:-1])
        and np.isfinite(v).all(),
        "packed sparse table",
    )
    return keys, v[order], tag[order]


def _angular(n):
    """Integrate 6 y^(p+1) (1-y)^(h+1) by an exact polynomial expansion.

    Columns are vac/T, phi, J with opposite charges, J with equal
    charges. The parallel J phase is the charge product. The other
    three tangent directions contribute 3x before taking magnitudes.
    """
    w = np.zeros((n + 1, n + 1, 4))
    for d in range(n + 1):
        norm = first = Fraction(0)
        for h in range(n - d + 1):
            p = n - d - h

            def integral(extra):
                return sum(
                    Fraction(6 * (-1)**k * math.comb(h + 1, k),
                             p + 2 + k + extra)
                    for k in range(h + 2)
                )

            a = integral(0)
            b = 2 * integral(1) - a
            _require(a > 0 and abs(b) <= a, "angular measure")
            norm += math.comb(n - d, h) * a
            first += math.comb(n - d, h) * b
            values = (
                a, 4 * (n + 4)**2 * b / 5,
                (3*b - a) / 10, (3*b + a) / 10,
            )
            w[d, h] = [float((-1)**h * t) for t in values]

        # Bernstein partition of unity against the normalized measure.
        _require(norm == 1 and first == 0, "angular normalization")
    return w


@njit(inline="always")
def _accumulate(buf, col, value):
    # Neumaier compensation for signed and absolute accumulators.
    for k in (0, 2):
        old = buf[col, k]
        new = old + value
        if abs(old) >= abs(value):
            buf[col, k + 1] += (old - new) + value
        else:
            buf[col, k + 1] += (value - new) + old
        buf[col, k] = new
        value = abs(value)


@njit
def _peers(n, current, keys, v, tag, rows, lo, hi, angular):
    width = 5 if current else 12
    result = np.empty((len(rows), 2, width))
    for r in range(len(rows)):
        i = rows[r]
        d = tag[i, 0]
        buf = np.zeros((8, 4))
        if not lo[r] <= i < hi[r]:
            raise ArithmeticError("matching base")

        # Right ranges come from the entire sorted table.
        for j in range(lo[r], hi[r]):
            distance = _pop(keys[i] ^ keys[j])
            h = distance // 2
            if distance & 1 or h + d > n or tag[j, 0] != d:
                raise ArithmeticError("rotation support")

            channel = 0
            if current:
                channel = 2 + int(tag[i, 1] == tag[j, 1])
            weight = angular[d, h, channel]

            for c in range(v.shape[1]):
                x = v[j, c]
                if x != 0.:
                    _accumulate(buf, c, x * weight)
                    if not current and c < 3:
                        _accumulate(buf, c + 5, x * angular[d, h, 1])

        # Factor the constant left coefficient out of each peer sum.
        for k in range(width):
            a = v[i, LEFT[k]]
            b = RIGHT[k]
            result[r, 0, k] = a * (buf[b, 0] + buf[b, 1])
            result[r, 1, k] = abs(a) * (buf[b, 2] + buf[b, 3])
    return result


def _array(archive, key, shape, dtype="<i8"):
    """Validate the NPY header and bounded payload before interpreting it."""
    fmt = np.lib.format
    with archive.open(key + ".npy") as stream:
        version = fmt.read_magic(stream)
        _require(version in ((1, 0), (2, 0), (3, 0)), "NPY version")
        header = (
            fmt.read_array_header_1_0 if version == (1, 0)
            else fmt.read_array_header_2_0
        )
        dims, fortran, actual = header(stream)
        _require(
            all(type(k) is int for k in dims) and dims == shape
            and actual.str == dtype and not actual.hasobject
            and actual.fields is None and actual.subdtype is None,
            "NPY shape or dtype",
        )
        size = math.prod(shape) * 8
        data = stream.read(size + 1)
        _require(len(data) == size, "NPY payload")
    return np.frombuffer(data, dtype=dtype).reshape(
        shape, order="F" if fortran else "C",
    )


def _family(n, current, archive, rules, coeff, angular):
    prefix = "j" if current else "f"
    keys, v, tag = _basis(n, current, rules, coeff)

    core = v[:, 0] != 0.
    first = v[:, 1] != 0.
    if not current:
        first |= v[:, 3] != 0.
    first &= ~core
    a, b = np.flatnonzero(core), np.flatnonzero(first)
    rows = np.concatenate((a, b)).astype("<i8", copy=False)
    sizes = np.array([len(a), len(b), len(keys)-len(rows)], dtype="<i8")
    _require(
        len(a) == (2 * (n - n % 2) if current else 1)
        and sizes[2] >= 0,
        "left support",
    )

    # Check the insertion before angular projection as well.
    _close(
        math.fsum(float(x)**2 for x in v[rows, 1]),
        math.fsum(float(x)*float(y) for x, y in zip(v[a, 0], v[a, 2])),
    )

    span = 1 << (2*n)
    base = (keys[rows] // span) * span
    lo = np.searchsorted(keys, base)
    hi = np.searchsorted(keys, base + span)
    ref = _peers(n, current, keys, v, tag, rows, lo, hi, angular)
    _require(np.isfinite(ref).all(), "reference peers")

    for suffix, expected in (
        ("rows", rows), ("keys", keys[rows]), ("sizes", sizes),
    ):
        observed = _array(archive, prefix + suffix, expected.shape)
        _require(np.array_equal(observed, expected), "integer records")

    raw = _array(archive, prefix + "peers", ref.shape, "<f8")
    _require(
        np.isfinite(raw).all() and np.all(raw[:, 1] >= 0.)
        and np.all(np.abs(raw[:, 0]) <= raw[:, 1] * (1. + 8.e-16)),
        "absolute peer mass",
    )
    error = np.abs(raw - ref)
    _require(
        np.all(error <= TOL * np.maximum(1., np.abs(ref)))
        and np.all(error <= PEER_ATOL + TOL * ref[:, 1:2, :]),
        "independent peer comparison",
    )
    zero = v[rows][:, LEFT[:raw.shape[2]]] == 0.
    _require(
        np.all(raw[:, 0][zero] == 0.) and np.all(raw[:, 1][zero] == 0.),
        "zero left coefficient",
    )

    def reduce_rows(table):
        values = [math.fsum(col) for col in table[:, 0].T]
        if current:
            return {"J": values}
        return {"vac": values[:5], "phi": values[5:10], "T": values[10:]}

    observed = reduce_rows(raw)
    independent = reduce_rows(ref)
    for name, values in observed.items():
        for x, y in zip(values, independent[name]):
            _close(x, y)
        if name != "T":
            _close(values[3], values[2])
            _close(independent[name][3], independent[name][2])

    return len(rows), observed, independent


def _norms(n, m):
    # The pole overlap is y^n. For J the sum of orbital weights vanishes.
    # Diagonal and distinct flips reduce the integrand to
    # sum_j m_j^2 * y^(n-1) * (1+3x)/5.
    z = 6 / ((n + 2) * (n + 3))
    orbital = math.fsum((j - (n - 1)/2)**2 for j in range(n))
    _close(m["vac"][0], z)
    _close(m["phi"][0], z * 4*n*(n + 4)/5)
    _close(m["J"][0], z * 4*n*orbital / (5*(n + 1)))
    _require(m["T"][0] >= -TOL, "stress norm")


def _spectrum(n, moments):
    """Analytic normalized metric ranks and centered two-column Ritz roots.

    The metric eigenvalues are 1 +/- |b|/sqrt(ac). At full rank,
    orthogonalizing Cv against v gives a symmetric tridiagonal
    insertion with off-diagonal sqrt((c-b^2/a)/a).
    """
    roots, ranks = {}, {}
    with localcontext() as ctx:
        ctx.prec = 64
        D = Decimal.from_float
        unit = Decimal(2*n - 1)

        for name, m in moments.items():
            a, b = map(D, m[:2])
            one = name + "1"
            ranks[one] = int(a > 0)
            roots[one] = [float(unit * (1 + b/a))] if a > 0 else []
            if name == "T":
                continue

            two = name + "2"
            c, d = D(m[2]), D(m[4])
            roots[two] = []
            ranks[two] = 0
            if a <= 0 or c <= 0:
                continue

            rho = abs(b) / (a*c).sqrt()
            ranks[two] = 1 + int(1 - rho > D(CUT) * (1 + rho))
            if ranks[two] != 2:
                continue

            mu = b/a
            g = c - mu*b
            _require(g > 0, "full-rank metric")
            tail = (d - 2*mu*c + mu*mu*b)/g
            center = (mu + tail)/2
            radius = (((mu - tail)/2)**2 + g/a).sqrt()
            roots[two] = [
                float(unit * (1 + center - radius)),
                float(unit * (1 + center + radius)),
            ]

    return ranks, roots


def _offsets(roots):
    gaps = {}
    for name in ("J1", "phi1", "J2", "phi2", "T1"):
        vacuum = roots["vac" + name[-1]]
        target = roots[name]
        gaps[name] = target[0] - vacuum[0] if target and vacuum else None
    v = roots["vac2"]
    gaps["S2"] = v[1] - v[0] if v else None
    return gaps


def _summary(doc, n, label, digest, observed, independent):
    _fields(doc, (
        "schema", "label", "n", "g", "raw_sha256",
        "moments", "roots", "ranks", "offsets",
    ))
    _require(
        doc["schema"] == "so3-first/1" and doc["label"] == label
        and type(doc["n"]) is int and doc["n"] == n
        and type(doc["g"]) is int and doc["g"] == 1
        and doc["raw_sha256"] == digest,
        "summary identity",
    )

    _fields(doc["moments"], observed)
    for name, values in observed.items():
        actual = doc["moments"][name]
        _require(
            type(actual) is list and len(actual) == len(values)
            and all(type(x) is float and math.isfinite(x) for x in actual)
            and actual == values,
            "signed fsum",
        )

    _norms(n, observed)
    _norms(n, independent)
    for m in (observed, independent):
        ranks, roots = _spectrum(n, m)
        _fields(doc["ranks"], ranks)
        _fields(doc["roots"], roots)
        for name, expected in roots.items():
            rank = doc["ranks"][name]
            actual = doc["roots"][name]
            _require(
                type(rank) is int and rank == ranks[name]
                and type(actual) is list and len(actual) == len(expected)
                and all(type(x) is float and math.isfinite(x) for x in actual)
                and actual == sorted(actual),
                "rank or ordered roots",
            )
            for x, y in zip(actual, expected):
                _close(x, y)

        for spectrum in (roots, doc["roots"]):
            gaps = _offsets(spectrum)
            _fields(doc["offsets"], gaps)
            for name, expected in gaps.items():
                x = doc["offsets"][name]
                if expected is None:
                    _require(x is None, "missing dependent offset")
                else:
                    _require(type(x) is float, "offset type")
                    _close(x, expected)


def run(label, source, out):
    """Write only the successful machine-readable audit to a fresh directory."""
    _require(type(label) is str and label in LABELS, "job label")
    n = LABELS[label]
    source, out = Path(source), Path(out)
    _require(
        source.is_dir() and out.is_dir()
        and source.resolve() != out.resolve() and not any(out.iterdir()),
        "audit directories",
    )

    def inventory():
        files = list(source.iterdir())
        _require(
            sorted(p.name for p in files) == ["raw.npz", "summary.json"]
            and all(p.is_file() and not p.is_symlink() for p in files),
            "source inventory",
        )

    inventory()
    _runtime()
    raw = source / "raw.npz"
    summary = source / "summary.json"
    raw_hash = _sha(raw)
    document = summary.read_bytes()
    summary_hash = hashlib.sha256(document).hexdigest()

    rules, coeff = _contacts(n)
    angular = _angular(n)
    rows, observed, independent = {}, {}, {}
    members = sorted(
        prefix + suffix + ".npy"
        for prefix in ("f", "j")
        for suffix in ("rows", "keys", "peers", "sizes")
    )

    # One family at a time. No pair matrix or full Hilbert basis is stored.
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        with zipfile.ZipFile(raw, "r") as archive:
            _require(
                sorted(x.orig_filename for x in archive.infolist()) == members,
                "archive inventory",
            )
            for current, prefix in ((False, "f"), (True, "j")):
                count, got, ref = _family(
                    n, current, archive, rules, coeff, angular,
                )
                rows[prefix] = count
                observed.update(got)
                independent.update(ref)

        _summary(
            _decode(document), n, label, raw_hash, observed, independent,
        )

    inventory()
    _require(
        _sha(raw) == raw_hash and _sha(summary) == summary_hash
        and not any(out.iterdir()),
        "input or output drift",
    )
    audit = {
        "schema": "so3-first-audit/1",
        "label": label,
        "n": n,
        "verified": True,
        "raw_sha256": raw_hash,
        "summary_sha256": summary_hash,
        "rows": rows,
        "checks": CHECKS,
    }
    payload = json.dumps(audit, sort_keys=True, allow_nan=False) + "\n"
    with (out / "audit.json").open("x", encoding="utf8") as stream:
        stream.write(payload)
