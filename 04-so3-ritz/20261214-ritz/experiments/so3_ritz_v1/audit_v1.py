"""audit_v1.py | Blind, independent SO(3) Ritz outcome verification.

Source hashes and original archive provenance remain the responsibility of the sealed dispatcher.
"""

import hashlib
import json
import re
from decimal import (
    Clamped, Context, Decimal as D, DivisionByZero, InvalidOperation,
    Overflow, ROUND_HALF_EVEN, Underflow, localcontext,
)
from fractions import Fraction as F
from math import comb
from pathlib import Path


WIDTH = {"vac": 5, "phi": 5, "J": 5, "T": 2}
CUT = F(1, 10**9)
NEW = D("1e-40")
OLD = D("1e-10")
RATIONAL = re.compile(r"-?[0-9]+(?:/[0-9]+)?")
DECIMAL = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?")


def require(condition):
    if not condition:
        raise ValueError("audit rejected")


def keys(obj, expected):
    require(type(obj) is dict and obj.keys() == set(expected))


def same(actual, expected):
    """Structural equality with strict JSON types, including bool versus int."""
    require(type(actual) is type(expected))
    if type(expected) is dict:
        keys(actual, expected)
        for k, value in expected.items():
            same(actual[k], value)
    elif type(expected) is list:
        require(len(actual) == len(expected))
        for a, b in zip(actual, expected):
            same(a, b)
    else:
        require(actual == expected)


def unique(pairs):
    obj = {}
    for k, v in pairs:
        require(k not in obj)
        obj[k] = v
    return obj


def reject_constant(_):
    raise ValueError("invalid JSON constant")


def read_json(path):
    require(path.is_file() and not path.is_symlink())
    raw = path.read_bytes()
    obj = json.loads(
        raw.decode("utf-8"),
        object_pairs_hook=unique,
        parse_float=D,
        parse_constant=reject_constant,
    )
    require(type(obj) is dict)
    return obj, hashlib.sha256(raw).hexdigest()


def directory(path, names):
    require(isinstance(path, Path) and path.is_dir() and not path.is_symlink())
    entries = list(path.iterdir())
    require({p.name for p in entries} == set(names))
    require(all(p.is_file() and not p.is_symlink() for p in entries))


def raw_hash(path):
    require(path.stat().st_size > 0)
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fraction(s):
    require(type(s) is str and RATIONAL.fullmatch(s))
    q = F(s)
    require(str(q) == s)
    return q


def energy(s):
    require(type(s) is str and DECIMAL.fullmatch(s))
    x = D(s)
    require(x.is_finite())
    return x


def number(x):
    require(type(x) in (int, D))
    x = D(x)
    require(x.is_finite())
    return x


def dec(q):
    return D(q.numerator) / D(q.denominator)


def near(actual, reference, tolerance):
    reference = number(reference)
    require(actual.is_finite())
    require(abs(actual - reference) <= tolerance * max(D(1), abs(reference)))


def cases_for(label):
    """Bind the supplied cases to the frozen plan, including stage membership."""
    require(type(label) is str)
    if label == "rsmcheck":
        sizes = full = frontier = [2, 3, 4]
        legacy = [3, 4]
    elif label == "rgrcheck":
        sizes = full = list(range(5, 14))
        frontier = [n for n in sizes if n != 12]
        legacy = [12]
    elif label == "rspcheck":
        sizes = list(range(14, 33)) + [48, 64, 96, 128, 256, 512, 1024]
        full = [14, 15, 16, 17, 20, 24, 32]
        frontier = [17]
        legacy = []
    else:
        raise ValueError("unknown audit job")

    prefix = label[:-5]
    jobs = {
        prefix + "all": {"sizes": full, "scalar_only": False},
        prefix + "fast": {"sizes": sizes, "scalar_only": True},
        prefix + "coh": {"sizes": sizes, "method": "analytic"},
        prefix + "front": {"sizes": frontier, "method": "frontier"},
    }
    if label == "rsmcheck":
        jobs[prefix + "shell"] = {"sizes": sizes, "method": "shell"}

    case, _ = read_json(Path(__file__).with_name("cases.json"))
    keys(case, ("sizes", "inputs", "legacy", "checks"))
    same(case["sizes"], sizes)
    same(case["inputs"], jobs)
    same(case["legacy"], legacy)
    return case, prefix


def load_inputs(case, prefix, inputs):
    expected = set(case["inputs"]) | {"first" + str(n) for n in case["legacy"]}
    keys(inputs, expected)
    data, hashes, versions = {}, {}, set()

    for label, spec in case["inputs"].items():
        folder = inputs[label]
        directory(folder, {"result.json"})
        doc, hashes[label] = read_json(folder / "result.json")
        points = doc.pop("points")
        require(type(points) is list)
        same([p["n"] for p in points], spec["sizes"])

        if "scalar_only" in spec:
            version = doc.pop("version")
            require(type(version) is str and version == "1.0.0")
            versions.add(version)
            same(doc, {
                "schema": "so3-ritz/1",
                "model": {
                    "g": 1, "V0": 1, "filling": "half",
                    "orbitals": spec["sizes"],
                },
                "scalar_only": spec["scalar_only"],
                "rank_cut": "1/1000000000",
            })
        else:
            same(doc, {
                "schema": "so3-ritz-validation/1",
                "method": spec["method"],
            })

        data[label[len(prefix):]] = dict(zip(spec["sizes"], points))

    require(len(versions) == 1)
    data["legacy"] = {}
    for n in case["legacy"]:
        label = "first" + str(n)
        folder = inputs[label]
        directory(folder, {"raw.npz", "summary.json"})
        doc, hashes[label] = read_json(folder / "summary.json")
        metadata = {
            "schema": "so3-first/1", "label": label, "n": n, "g": 1,
            "raw_sha256": raw_hash(folder / "raw.npz"),
        }
        keys(doc, set(metadata) | {"moments", "roots", "ranks", "offsets"})
        same({k: doc[k] for k in metadata}, metadata)
        data["legacy"][n] = doc

    return data, hashes


def moments(n, obj, channels):
    require(type(n) is int and n >= 2)
    keys(obj, channels)
    z = F(6, (n + 2) * (n + 3))
    orbital_sum = F(n * (n * n - 1), 12)
    norms = {
        "vac": z,
        "phi": z * 4 * n * (n + 4) / 5,
        "J": z * 4 * n * orbital_sum / (5 * (n + 1)),
    }
    result = {}
    for channel in channels:
        column = obj[channel]
        require(type(column) is list and len(column) == WIDTH[channel])
        v = tuple(map(fraction, column))
        a, b = v[:2]
        require(a+b >= 0)  # (H/U) on the seed, positive at g=1
        if channel == "T":
            # Trace norm of the quadrupole kernel after removing one-body
            # contractions. This seed is non-null in the specified model.
            q = [F(3*(t-n+1)**2,n*(n-1))-1 for t in range(2*n-1)]
            w = [comb(n-1,i) for i in range(n)]
            trace = [sum(q[i+j]*w[i]*w[j]/comb(2*n-2,i+j)
                         for j in range(n)) for i in range(n)]
            predicted = F(6,n*(n+1))*(sum(t*t for t in q)
                        - F(4,n+2)*sum(v*v for v in trace))
            require(a == predicted and a > 0)
        else:
            _, _, c, k11, d = v
            require(a == norms[channel] and c == k11 and c >= 0)
            require(c+d >= 0 and (a+b)*(c+d) >= (b+c)**2)
            determinant = a * c - b * b
            require(determinant >= 0)
            if determinant == 0:
                require(a * d == b * c)
        result[channel] = v
    return result


def check_coherent(n, m):
    """Check every analytic moment, including phi outside the full-solver grid.

    Evaluate the supplied coherent-state identities with binomial coefficients
    and exact beta-integral ratios, independently of the reference worker.
    """
    a, b = F(1, n), F(1, 2 * n - 1)
    total = sum(comb(n - 1 + j, j)**2 for j in range(n))
    tau = F(total, ((2 * n - 1) * comb(2 * n - 2, n - 1))**2)
    cubic = (
        2 * b * (3 * a + b) - 8 * tau,
        6 * a * (b - a) - b * (3 + 4 * b) + 6 * tau,
        2 * a * (3 - 2 * a),
        F(-1),
    )

    for channel, v in m.items():
        def integral(i, j):
            q = F(6, (i + j + 3) * comb(i + j + 2, j + 1))
            if channel == "phi":
                q *= F(4 * (n + 4)**2 * (i - j), 5 * (i + j + 4))
            return q

        require(v[0] == integral(n, 0))
        require(v[1] == -integral(n - 1, 1))
        require(v[2] == (
            b * integral(n - 2, 0)
            - 2 * a * integral(n - 2, 1)
            + integral(n - 2, 2)
        ))
        require(v[4] == sum(
            coefficient * integral(n - 3, j)
            for j, coefficient in enumerate(cubic)
        ))


def radical(h, plus=0, minus=0):
    """Evaluate h + sqrt(plus) - sqrt(minus) without subtractive cancellation."""
    require(plus >= 0 and minus >= 0)
    if h < 0:
        return radical(-h, minus, plus).copy_negate()

    x, y = dec(h), dec(plus).sqrt()
    if not minus:
        return x + y

    denominator = x + y + dec(minus).sqrt()
    t = h * h + plus - minus
    cross = 2 * x * y
    if t >= 0:
        numerator = dec(t) + cross
    else:
        numerator = dec(4 * h * h * plus - t * t) / (cross - dec(t))
    return numerator / denominator


def pencil(n, m):
    """Return exact ranks and (center, squared half-separation) per pencil.

    For C eigenvalue e, det(D-eG) = A e² - B e + P.
    Convert the polynomial invariants directly to H = U(1+C).
    """
    u = 2 * n - 1
    ranks, levels = {}, {}
    for channel, v in m.items():
        a, b = v[:2]
        one = channel + "1"
        ranks[one] = int(a > 0)
        levels[one] = (u * (a + b) / a, F(0)) if a > 0 else None

        if channel == "T":
            continue

        two = channel + "2"
        c, d = v[2], v[4]
        A = a * c - b * b
        levels[two] = None
        if a <= 0 or c <= 0:
            ranks[two] = 0
            continue

        # Strict normalized-metric cutoff, with no square-root rounding.
        # det(G_normalized) > 4 epsilon / (1 + epsilon)^2.
        full = A * (1 + CUT)**2 > 4 * CUT * a * c
        ranks[two] = 2 if full else 1
        if not full:
            continue

        B = a * d - b * c
        P = b * d - c * c
        center = u * (2 * A + B) / (2 * A)
        radius2 = u * u * (B * B - 4 * A * P) / (4 * A * A)
        variance = u * u * A / (a * a)
        require(radius2 > 0)
        require(radius2 == variance + (center - levels[one][0])**2)
        levels[two] = (center, radius2)

    return ranks, levels


def spectrum(levels):
    roots, offsets = {}, {}
    for key, level in levels.items():
        if level is None:
            roots[key] = []
            continue
        h, r = level
        roots[key] = [radical(h, 0, r)]
        if key.endswith("2"):
            roots[key].append(radical(h, r, 0))
            require(roots[key][0] < roots[key][1])

    vac = levels["vac2"]
    offsets["S2"] = None if vac is None else dec(4 * vac[1]).sqrt()
    for key, level in levels.items():
        if key.startswith("vac"):
            continue
        base = levels["vac" + key[-1]]
        offsets[key] = None
        if level is not None and base is not None:
            offsets[key] = radical(level[0] - base[0], base[1], level[1])
    return roots, offsets


def scalar_fields(n, vacuum, levels):
    a, b, c = vacuum[:3]
    variance_c = (a * c - b * b) / (a * a)
    identity = F(
        (n - 1) * (n - 2) * (n + 2) * (n + 3),
        n * n * (n + 1)**2 * (2 * n - 1),
    )
    require(variance_c == identity)
    variance_h = (2 * n - 1)**2 * variance_c
    fields = {
        "variance_H": str(variance_h),
        "gap_squared": None,
        "center_H": None,
    }
    if levels["vac2"] is not None:
        center, radius2 = levels["vac2"]
        require(radius2 >= variance_h)
        fields["gap_squared"] = str(4 * radius2)
        fields["center_H"] = str(center)
    return fields


def check_spectrum(point, ranks, roots, offsets, tolerance):
    same(point["ranks"], ranks)
    require(type(roots) is dict and type(offsets) is dict)
    keys(point["roots"], roots)
    keys(point["offsets"], offsets)

    for key, ref in roots.items():
        observed = point["roots"][key]
        require(type(ref) is list and type(observed) is list)
        require(len(observed) == len(ref))
        values = list(map(energy, observed))
        targets = list(map(number, ref))
        if len(values) == 2:
            require(values[0] < values[1] and targets[0] < targets[1])
        for x, y in zip(values, targets):
            near(x, y, tolerance)

    for key, ref in offsets.items():
        observed = point["offsets"][key]
        if ref is None:
            require(observed is None)
        else:
            x = energy(observed)
            near(x, ref, tolerance)
            if key == "S2":
                require(x > 0 and number(ref) > 0)


def solver_point(n, point, scalar_only):
    keys(point, ("n", "moments", "ranks", "roots", "offsets", "scalar"))
    same(point["n"], n)
    channels = ("vac",) if scalar_only else WIDTH
    m = moments(n, point["moments"], channels)
    ranks, levels = pencil(n, m)
    roots, offsets = spectrum(levels)
    check_spectrum(point, ranks, roots, offsets, NEW)
    fields = scalar_fields(n, m["vac"], levels)
    same(point["scalar"], fields)
    return m, ranks, fields


def direct_moments(m, reference):
    keys(reference, WIDTH)
    for channel, width in WIDTH.items():
        values = reference[channel]
        require(type(values) is list and len(values) == width)
        for x, y in zip(m[channel], values):
            near(dec(x), y, OLD)


def audit(label, inputs):
    case, prefix = cases_for(label)
    data, hashes = load_inputs(case, prefix, inputs)
    checks = {"input_identity"}
    full_moments = {}

    for n in case["sizes"]:
        fast, ranks, fields = solver_point(n, data["fast"][n], True)

        analytic = data["coh"][n]
        keys(analytic, ("n", "moments", "scalar"))
        same(analytic["n"], n)
        coherent = moments(n, analytic["moments"], ("vac", "phi"))
        check_coherent(n, coherent)
        require(fast["vac"] == coherent["vac"])
        same(analytic["scalar"], {
            "status": "TRIAL_ONLY" if ranks["vac2"] == 2 else "MISSING",
            "rank": ranks["vac2"],
            "S2_squared": fields["gap_squared"],
            "residual_verified": False,
        })

        if n in data["all"]:
            full, full_ranks, full_fields = solver_point(n, data["all"][n], False)
            require(full["vac"] == fast["vac"])
            require(full["phi"] == coherent["phi"])
            same(full_fields, fields)
            for k, rank in ranks.items():
                same(full_ranks[k], rank)
            for key in ("vac1","vac2"):
                same(data["all"][n]["roots"][key],data["fast"][n]["roots"][key])
            same(data["all"][n]["offsets"]["S2"],data["fast"][n]["offsets"]["S2"])
            full_moments[n] = full

    checks.update({
        "analytic_scalar", "canonical_fractions", "channel_dimensions",
        "independent_roots", "metric_rank", "missing_propagation",
        "normalized_energies", "ordered_separation", "projected_moments",
        "seed_norms", "variance_bound",
    })

    for role, name in (("front", "first_layer"), ("shell", "explicit_shell")):
        if role not in data:
            continue
        require(bool(data[role]))
        for n, reference in data[role].items():
            keys(reference, ("n", "moments"))
            same(reference["n"], n)
            require(full_moments[n] == moments(n, reference["moments"], WIDTH))
        checks.add(name)

    if data["legacy"]:
        for n, reference in data["legacy"].items():
            direct_moments(full_moments[n], reference["moments"])
            check_spectrum(
                data["all"][n],
                reference["ranks"],
                reference["roots"],
                reference["offsets"],
                OLD,
            )
        checks.add("legacy_deterministic")

    same(case["checks"], sorted(checks))
    return {
        "schema": "so3-ritz-audit/1",
        "verified": True,
        "sizes": case["sizes"],
        "checks": sorted(checks),
        "inputs": hashes,
    }


def run(label, inputs, out):
    """Publish only a fully verified receipt. Never expose rejected input values."""
    try:
        directory(out, set())
        context = Context(
            prec=112,
            rounding=ROUND_HALF_EVEN,
            Emin=-999999,
            Emax=999999,
            capitals=1,
            clamp=0,
            flags=[],
            traps=[InvalidOperation, DivisionByZero, Overflow, Underflow, Clamped],
        )
        with localcontext(context):
            receipt = audit(label, inputs)
            payload = (
                json.dumps(receipt, sort_keys=True, allow_nan=False) + "\n"
            ).encode("ascii")

        directory(out, set())
        destination = out / "audit.json"
        stream = destination.open("xb")
        try:
            with stream:
                require(stream.write(payload) == len(payload))
        except BaseException:
            destination.unlink(missing_ok=True)
            raise
        return
    except Exception:
        pass
    raise ValueError("sealed audit failed") from None
