#!/usr/bin/env python3
"""verify_release.py -- independent, read-only publication acceptance.

Run from the assigned repository root with Python 3.8+ in isolated mode:
    python -I -B verify_release.py

The dispatcher supplies the verified worktree and branch. This script does
not access Git, execute project code, contact external services or write files.

Scope:
  * Check the two publication receipts, three specified proof files,
    allowlisted publication sources, ZIP members and loose copies.
  * Reconstruct the published quantities from rational moments using
    centered moments and independently bounded square roots.
  * Check the published tables, displayed precision and chart geometry.

Limits:
  * The supplied receipts and proofs are local trust anchors. This does not
    authenticate their Git history or revalidate remote execution.
  * The dimension publication contains selected moments. Its original
    full-input hashes can be linked to the proofs, but the unpublished
    channels and the full-input bytes cannot be independently recovered.
  * This is a postprocessing audit. It does not regenerate primary moments,
    certify the full spectrum or establish a physical interpretation.
  * The chart checks target the frozen Matplotlib layout. They are not a
    general PDF validator or a review of typography and scientific prose.
  * Prepared for dispatcher execution. No execution result is implied.
"""

import io
import json
import math
import re
import stat
import struct
import sys
import warnings
import zipfile
import zlib

from collections import namedtuple
from contextlib import redirect_stdout, redirect_stderr
from decimal import Context, Decimal as D, ROUND_HALF_EVEN, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path


EXP = "experiments/so3_ritz_v1/"
SCRATCH = "scratch/so3_ritz_v1/"

SCALAR_SIZES = list(range(2, 33)) + [48, 64, 96, 128, 256, 512, 1024]
CALIBRATION_SIZES = list(range(2, 18)) + [20, 24, 32]

STAGES = (
    ("small3", "small_check3", "rsmfast", "rsmall", "rsmcheck"),
    ("grid1", "grid_check1", "rgrfast", "rgrall", "rgrcheck"),
    ("span1", "span_check1", "rspfast", "rspall", "rspcheck"),
)

SCALAR_GROUPS = (
    SCALAR_SIZES[:3],
    SCALAR_SIZES[3:12],
    SCALAR_SIZES[12:],
)
CALIBRATION_GROUPS = (
    CALIBRATION_SIZES[:3],
    CALIBRATION_SIZES[3:12],
    CALIBRATION_SIZES[12:],
)

SCALAR_SOURCES = (
    "plan.md", "plan.json", "proof.py", "campaign.py",
    "publication.md", "publish_s.py", "render_s.py", "verify_s.py",
)

DIMENSION_SOURCES = tuple(
    EXP + name for name in (
        "plan.md", "plan.json", "proof.py", "campaign.py",
        "dimensions.md", "publish_dimensions.py", "render_dimensions.py",
        "test_dimensions.py", "plotcheck.py", "dimfixture3.json",
    )
) + (
    "so3_dimensions/dimensions.py",
    "so3_dimensions/verify_dimensions.py",
)

MODULES = {
    "produce_v1": [
        EXP + "produce_v1.py",
        *[
            "so3_ritz/src/so3_ritz/" + name + ".py"
            for name in ("__init__", "cli", "solver", "wick",
                         "orbitals", "singlet")
        ],
    ],
    "validate_v1": [
        EXP + "validate_v1.py",
        "so3_ritz/validation/scalar.py",
        "so3_ritz/validation/frontier.py",
        "so3_ritz/validation/shell.py",
    ],
    "audit_v1": [EXP + "audit_v1.py"],
}

SCALAR_HEADER = (
    "N,rank,status,E_minus,E_plus,S2,twice_sigma,S2_over_2sqrt2N,"
    "variance_H_exact,gap_squared_exact,center_H_exact"
)

DIMENSION_HEADER = (
    "N,S2,J2,T1,J1,DeltaS_J2,DeltaS_T1,DeltaS_J1,"
    "scale_T1_over_J2,scale_T1_over_J1,status_J2,status_T1,status_J1"
)

HEX64 = re.compile(r"[0-9a-f]{64}")
HEX40 = re.compile(r"[0-9a-f]{40}")
RATIONAL = re.compile(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?")
NUMBER = re.compile(
    r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:E[+-]?[0-9]+)?"
)

TOLERANCE = Q(1, 10**40)
RADICAL_SCALE = 10**160
SCALE_SQUARED = RADICAL_SCALE**2
CUTOFF_DENOMINATOR = 10**9

Pencil = namedtuple("Pencil", "first rank variance center gap2")


class AcceptanceError(Exception):
    pass


def need(condition):
    if not condition:
        raise AcceptanceError()


def canonical(obj):
    return (
        json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n"
    ).encode("ascii")


def identical(a, b):
    # JSON encoding distinguishes booleans from integers.
    need(canonical(a) == canonical(b))


def unique_object(items):
    result = {}
    for key, value in items:
        need(key not in result)
        result[key] = value
    return result


def reject_constant(_):
    raise AcceptanceError()


def decode_json(data):
    return json.loads(
        data.decode("utf-8"),
        object_pairs_hook=unique_object,
        parse_constant=reject_constant,
    )


def digest(data):
    return sha256(data).hexdigest()


def valid_hash(value):
    return type(value) is str and HEX64.fullmatch(value) is not None


def positive_integer(value):
    return type(value) is int and value > 0


def checked_path(relative, directory=False):
    # All callers construct paths from fixed allowlisted names.
    rel = Path(relative)
    need(not rel.is_absolute() and not rel.drive)
    need(rel.parts and all(p not in ("", ".", "..") for p in rel.parts))
    path = Path(".")
    for index, part in enumerate(rel.parts):
        path = path / part
        entry = path.lstat()
        need(not stat.S_ISLNK(entry.st_mode))
        need(not (getattr(entry, "st_file_attributes", 0) & 0x400))
        if index < len(rel.parts) - 1 or directory:
            need(stat.S_ISDIR(entry.st_mode))
        else:
            need(stat.S_ISREG(entry.st_mode))
    return path


def read(relative):
    return checked_path(relative).read_bytes()


def source_digests():
    scalar = {name: digest(read(EXP + name)) for name in SCALAR_SOURCES}
    dimensions = {name: digest(read(name)) for name in DIMENSION_SOURCES}
    for name in ("plan.md", "plan.json", "proof.py", "campaign.py"):
        need(scalar[name] == dimensions[EXP + name])

    fixed = {
        EXP + name: scalar[name]
        for name in ("plan.md", "plan.json", "proof.py", "campaign.py")
    }
    fixed[EXP + "dimensions.md"] = dimensions[EXP + "dimensions.md"]
    for group in MODULES.values():
        for path in group:
            fixed[path] = digest(read(path))
    return scalar, dimensions, fixed


def verify_proofs(fixed):
    plan = decode_json(read(EXP + "plan.json"))
    need(plan["schema"] == "so3-ritz-plan/1")
    identical(plan["modules"], MODULES)
    stages = plan["stages"]

    hashes = {}
    evidence = {}
    common_sources = None

    for index, (primary, review, fast, full, audit) in enumerate(STAGES):
        producer = stages[primary]["jobs"]
        review_plan = stages[review]
        need(review_plan["source"] == primary)
        need(set(review_plan["jobs"]) == {audit})
        reviewer = review_plan["jobs"][audit]
        need(reviewer["entry"] == "audit_v1")
        need(set(reviewer["inputs"]) == set(producer))
        need(len(reviewer["inputs"]) == len(producer))
        need(set(reviewer["cases"]["inputs"]) == set(producer))
        identical(reviewer["cases"]["sizes"], SCALAR_GROUPS[index])
        identical(reviewer["cases"]["legacy"], reviewer["legacy"])

        for key, job in producer.items():
            identical(reviewer["cases"]["inputs"][key], job["cases"])

        for key, scalar_only, sizes in (
            (fast, True, SCALAR_GROUPS[index]),
            (full, False, CALIBRATION_GROUPS[index]),
        ):
            need(producer[key]["entry"] == "produce_v1")
            identical(
                producer[key]["cases"],
                {"scalar_only": scalar_only, "sizes": sizes},
            )

        need({
            key for key, job in producer.items()
            if job["entry"] == "produce_v1"
        } == {fast, full})

        data = read(EXP + "proofs/" + review + ".json")
        proof = decode_json(data)
        need(set(proof) == {"stage", "verified", "jobs", "sources", "records"})
        need(proof["stage"] == review and proof["verified"] is True)
        need(set(proof["records"]) == {primary, review})
        need(all(valid_hash(h) for h in proof["records"].values()))
        need(set(proof["jobs"]) == set(producer) | {audit})
        need(all(valid_hash(h) for h in proof["sources"].values()))

        for path, expected in fixed.items():
            need(proof["sources"][path] == expected)

        if common_sources is None:
            common_sources = proof["sources"]
        else:
            identical(proof["sources"], common_sources)

        for name, item in proof["jobs"].items():
            need(set(item) == {
                "sha256", "receipt", "runtime", "peak_kib", "cpu_seconds",
            })
            for field in ("sha256", "receipt", "runtime"):
                need(valid_hash(item[field]))
            need(positive_integer(item["peak_kib"]))
            need(item["peak_kib"] <= 6 * 1024**2)
            cpu = item["cpu_seconds"]
            need(type(cpu) in (float, int))
            need(math.isfinite(cpu) and 0 <= cpu < 3800)
            need(name not in evidence)
            evidence[name] = item["sha256"]

        hashes[review] = digest(data)

    return hashes, evidence


def verify_archive(ticket, archive, members, receipt):
    folder = SCRATCH + ticket + "/"
    expected_names = set(members) | {archive}
    need(set(receipt["files"]) == expected_names)
    need(all(valid_hash(h) for h in receipt["files"].values()))

    root_names = {name.split("/", 1)[0] for name in expected_names}
    directory = checked_path(folder, directory=True)
    need({p.name for p in directory.iterdir()} == root_names)

    subdirs = {name.split("/", 1)[0] for name in members if "/" in name}
    for subdir in subdirs:
        expected = {
            name.split("/", 1)[1] for name in members
            if name.startswith(subdir + "/")
        }
        location = checked_path(folder + subdir, directory=True)
        need({p.name for p in location.iterdir()} == expected)

    payload = {}
    for name in sorted(members):
        content = read(folder + name)
        need(digest(content) == receipt["files"][name])
        payload[name] = content

    packed = read(folder + archive)
    need(digest(packed) == receipt["files"][archive])

    with zipfile.ZipFile(io.BytesIO(packed), "r") as bundle:
        need(bundle.namelist() == sorted(members))
        need(len(bundle.infolist()) == len(members))
        for info in bundle.infolist():
            name = info.filename
            need(info.orig_filename == name and name in payload)
            need(not info.is_dir() and not (info.flag_bits & 1))
            need(not stat.S_ISLNK(info.external_attr >> 16))
            need(info.compress_type == zipfile.ZIP_DEFLATED)
            need(info.file_size == len(payload[name]))
            need(info.CRC == (zlib.crc32(payload[name]) & 0xffffffff))
            need(bundle.read(info) == payload[name])

    return payload


def publication(scalar, sources, proof_hashes, evidence):
    ticket = "s_report1" if scalar else "dimensions1"
    archive = "S-results.zip" if scalar else "DeltaS.zip"
    prefix = "raw/" if scalar else "moments/"
    stem = "scalar" if scalar else "dimensions"
    markdown = "report.md" if scalar else "dimensions.md"

    keys = [stage[2 if scalar else 3] for stage in STAGES]
    members = {
        stem + ".csv", stem + ".pdf", stem + ".png",
        markdown, "sources.json",
        *(prefix + key + ".json" for key in keys),
    }

    receipt = decode_json(read(EXP + ticket + ".json"))
    size_key = "points" if scalar else "verified_sizes"
    need(set(receipt) == {
        "ticket", "verified", "commit", "files", "proofs", "sources",
        size_key,
    })
    need(receipt["ticket"] == ticket and receipt["verified"] is True)
    need(type(receipt["commit"]) is str)
    need(HEX40.fullmatch(receipt["commit"]) is not None)
    identical(receipt["sources"], sources)
    identical(receipt["proofs"], proof_hashes)
    identical(receipt[size_key], 38 if scalar else CALIBRATION_SIZES)

    data = verify_archive(ticket, archive, members, receipt)
    manifest = decode_json(data["sources.json"])
    need(canonical(manifest) == data["sources.json"])

    expected_keys = {
        "files", "proofs", "inputs", "commit", "version", "plot", "output",
    }
    if not scalar:
        expected_keys.add("sizes")
        identical(manifest["sizes"], CALIBRATION_SIZES)

    need(set(manifest) == expected_keys)
    need(manifest["commit"] == receipt["commit"])
    need(manifest["version"] == "1.0.0")
    identical(manifest["files"], sources)
    identical(manifest["proofs"], proof_hashes)
    identical(manifest["output"], {
        name: digest(content)
        for name, content in data.items() if name != "sources.json"
    })

    need(set(manifest["inputs"]) == set(keys))
    job_ids = set()
    for key in keys:
        meta = manifest["inputs"][key]
        need(set(meta) == {"sha256", "job"})
        need(meta["sha256"] == evidence[key])
        need(positive_integer(meta["job"]))
        need(meta["job"] not in job_ids)
        job_ids.add(meta["job"])
        if scalar:
            need(digest(data[prefix + key + ".json"]) == evidence[key])

    return data, manifest, job_ids


def fraction(text):
    need(type(text) is str and RATIONAL.fullmatch(text) is not None)
    top, separator, bottom = text.partition("/")
    numerator = int(D(top))
    denominator = int(D(bottom)) if separator else 1
    need(top != "-0")
    need(not separator or denominator > 1)
    need(math.gcd(abs(numerator), denominator) == 1)
    return Q(numerator, denominator)


def fraction_text(value):
    if value is None:
        return None
    top = format(D(value.numerator), "f")
    if value.denominator == 1:
        return top
    return top + "/" + format(D(value.denominator), "f")


def decimal_value(q):
    return D(q.numerator) / D(q.denominator)


def root_text(value):
    need(value.is_finite())
    return "0" if not value else str(value)


def single(q):
    return (q, q)


def radical(q):
    """Rational enclosure of sqrt(q) using integer arithmetic."""
    need(q >= 0)
    scaled, remainder = divmod(q.numerator * SCALE_SQUARED, q.denominator)
    lower = math.isqrt(scaled)
    exact = lower * lower == scaled and remainder == 0
    return (
        Q(lower, RADICAL_SCALE),
        Q(lower + int(not exact), RADICAL_SCALE),
    )


def difference(a, b):
    if a is None or b is None:
        return None
    return a[0] - b[1], a[1] - b[0]


def multiply(a, factor):
    if a is None:
        return None
    need(factor > 0)
    return factor * a[0], factor * a[1]


def positive(a):
    if a is None:
        return False
    need(a[0] <= a[1])
    if a[0] > 0:
        return True
    if a[1] <= 0:
        return False
    raise AcceptanceError()


def quotient(a, b, factor=Q(1)):
    if a is None or not positive(b):
        return None
    need(a[0] >= 0 and factor > 0)
    return factor * a[0] / b[1], factor * a[1] / b[0]


def check_number(text, bounds):
    """Check sign and frozen tolerance against an independent enclosure."""
    if bounds is None:
        need(text is None or text == "")
        return
    need(type(text) is str and NUMBER.fullmatch(text) is not None)
    value = D(text)
    need(value.is_finite())
    q = Q(value)
    low, high = bounds
    need(low <= high)
    if low > 0:
        need(q > 0)
    elif high < 0:
        need(q < 0)
    else:
        need(low == high == q == 0)

    # This uses the smallest possible magnitude in the enclosure.
    allowed = TOLERANCE * max(Q(1), low, -high)
    need(max(abs(q - low), abs(q - high)) <= allowed)


def tensor_norm(n):
    """Contract the trace and partial trace of the quadrupole kernel."""
    weights = [math.comb(n - 1, i) for i in range(n)]
    coefficients = [
        Q(3 * (t - n + 1)**2, n * (n - 1)) - 1
        for t in range(2 * n - 1)
    ]
    need(sum(coefficients) == 0)
    partial = [Q(0) for _ in range(n)]
    for i, wi in enumerate(weights):
        for j, wj in enumerate(weights):
            t = i + j
            partial[i] += coefficients[t] * Q(
                wi * wj, math.comb(2 * n - 2, t)
            )
    need(sum(partial) == 0)
    norm = Q(6, n * (n + 1)) * (
        sum(x*x for x in coefficients)
        - Q(4, n + 2) * sum(x*x for x in partial)
    )
    need(norm > 0)
    return norm


def reduce_channel(n, channel, encoded):
    """Recover the pencil from central moments of H.

    With mean e, variance v and third central moment w, the two shifted
    roots satisfy x^2 - (w/v)x - v = 0. This construction avoids
    diagonalizing the production pencil or consuming its stored roots.
    """
    need(channel in ("vac", "J", "T"))
    need(type(encoded) is list)
    need(len(encoded) == (2 if channel == "T" else 5))
    values = [fraction(x) for x in encoded]
    a, b = values[:2]
    u = 2 * n - 1
    z = Q(6, (n + 2) * (n + 3))

    if channel == "vac":
        need(a == z)
        need((n + 1) * b == -2 * a)
    elif channel == "J":
        need(a == z * Q(n*n*(n - 1), 15))
    else:
        need(a == tensor_norm(n))

    need(a > 0 and a + b >= 0)
    mu = b / a
    first = u * (1 + mu)
    if channel == "T":
        return Pencil(first, None, None, None, None)

    c, repeated, d = values[2:]
    need(c == repeated and c >= 0)
    determinant = a*c - b*b
    need(determinant >= 0)
    need(c + d >= 0)
    need((a + b) * (c + d) >= (b + c)**2)
    if determinant == 0:
        need(a*d == b*c)

    variance = u*u * (c/a - mu*mu)
    third = u**3 * (d/a - 3*mu*c/a + 2*mu**3)
    need(variance >= 0)

    if channel == "vac":
        predicted = Q(
            u * (n - 1) * (n - 2) * (n + 2) * (n + 3),
            n*n * (n + 1)**2,
        )
        need(variance == predicted)

    # Use det(G_normalized) to implement the strict relative cutoff.
    k = CUTOFF_DENOMINATOR
    if c == 0:
        rank = 0
    elif determinant * (k + 1)**2 > 4*k*a*c:
        rank = 2
    else:
        rank = 1

    if rank != 2:
        return Pencil(first, rank, variance, None, None)

    need(variance > 0)
    asymmetry = third / variance
    center = first + asymmetry / 2
    gap2 = asymmetry**2 + 4*variance
    need(gap2 > 0 and gap2 >= 4*variance)
    need(center > 0 and 4*center*center >= gap2)
    need((first - center)**2 + variance == gap2 / 4)
    return Pencil(first, rank, variance, center, gap2)


def lower_bound(p):
    if p.rank != 2:
        return None
    if 4*p.center**2 == p.gap2:
        return single(Q(0))
    return difference(single(p.center), radical(p.gap2 / 4))


def upper_bound(p):
    if p.rank != 2:
        return None
    low, high = radical(p.gap2 / 4)
    return p.center + low, p.center + high


def gap_bounds(p):
    return radical(p.gap2) if p.rank == 2 else None


def lower_difference_bounds(source, vacuum):
    result = difference(lower_bound(source), lower_bound(vacuum))
    if result is None or result[0] > 0 or result[1] < 0:
        return result

    # Resolve exact cancellation algebraically. An unresolved sign fails.
    offset = source.center - vacuum.center
    b = vacuum.gap2 / 4
    c = source.gap2 / 4
    if offset == 0:
        need(b == c)
    else:
        r = (c - b - offset**2) / (2*offset)
        need(r >= 0 and r + offset >= 0 and r*r == b)
    return single(Q(0))


def scalar_point(n, point):
    need(type(point["n"]) is int and point["n"] == n)
    need(set(point["moments"]) == {"vac"})
    moments = point["moments"]["vac"]
    p = reduce_channel(n, "vac", moments)

    # Reconstruct the frozen 90-digit serialization separately from
    # the integer-radical checks below.
    with localcontext(Context(prec=90, rounding=ROUND_HALF_EVEN)):
        first = root_text(decimal_value(p.first))
        pair = []
        gap = None
        if p.rank == 2:
            upper = decimal_value(p.center) + decimal_value(p.gap2 / 4).sqrt()
            product = p.center**2 - p.gap2 / 4
            lower = decimal_value(product) / upper
            need(lower < upper)
            pair = [root_text(lower), root_text(upper)]
            gap = root_text(decimal_value(p.gap2).sqrt())

    reconstructed = {
        "n": n,
        "moments": {"vac": moments},
        "ranks": {"vac1": 1, "vac2": p.rank},
        "roots": {"vac1": [first], "vac2": pair},
        "offsets": {"S2": gap},
        "scalar": {
            "variance_H": fraction_text(p.variance),
            "gap_squared": fraction_text(p.gap2),
            "center_H": fraction_text(p.center),
        },
    }
    identical(point, reconstructed)

    check_number(first, single(p.first))
    lo, hi = pair if pair else ("", "")
    check_number(lo, lower_bound(p))
    check_number(hi, upper_bound(p))
    check_number(gap, gap_bounds(p))

    if pair:
        need(Q(D(lo)) < Q(D(hi)))
        delta = Q(D(hi)) - Q(D(lo))
        need(abs(delta - Q(D(gap))) <= TOLERANCE * max(1, abs(delta)))

    with localcontext(Context(prec=80, rounding=ROUND_HALF_EVEN)):
        twice_sigma = str(2 * decimal_value(p.variance).sqrt())
        normalized = str(D(gap) / (2 * D(2*n).sqrt())) if pair else ""

    check_number(twice_sigma, radical(4*p.variance))
    normalized_bounds = radical(p.gap2 / (8*n)) if pair else None
    check_number(normalized, normalized_bounds)

    row = [
        str(n), str(p.rank), "TRIAL" if pair else "MISSING",
        lo, hi, gap or "", twice_sigma, normalized,
        fraction_text(p.variance),
        fraction_text(p.gap2) or "",
        fraction_text(p.center) or "",
    ]
    return row, p, moments


def scalar_rows(payload):
    rows = []
    overlaps = {}
    for index, stage in enumerate(STAGES):
        key = stage[2]
        sizes = SCALAR_GROUPS[index]
        raw = payload["raw/" + key + ".json"]
        doc = decode_json(raw)
        points = doc["points"]
        need(type(points) is list and len(points) == len(sizes))

        expected = {
            "schema": "so3-ritz/1",
            "version": "1.0.0",
            "scalar_only": True,
            "rank_cut": "1/1000000000",
            "model": {
                "g": 1, "V0": 1, "filling": "half", "orbitals": sizes,
            },
            "points": points,
        }
        need(canonical(expected) == raw)

        for n, point in zip(sizes, points):
            need(n not in overlaps)
            row, pencil, raw_vacuum = scalar_point(n, point)
            overlaps[n] = (pencil, raw_vacuum, row[5])
            rows.append(row)

    need(len(rows) == len(overlaps) == 38)
    need([int(r[0]) for r in rows] == SCALAR_SIZES)
    return rows, overlaps


def serialized_lower_difference(source, vacuum):
    """Reconstruct the specified 90-digit radical evaluation.

    The separate rational interval calculation checks the mathematical
    quantity independently of this serialization calculation.
    """
    if source.rank != 2 or vacuum.rank != 2:
        return None

    a = source.center - vacuum.center
    b, c = vacuum.gap2 / 4, source.gap2 / 4
    if b == c:
        return decimal_value(a)

    direction = 1
    if a < 0:
        direction = -1
        a, b, c = -a, c, b

    x = a*a + b - c
    y = 4*a*a*b
    if not y:
        numerator = decimal_value(x)
    elif x >= 0:
        numerator = decimal_value(x) + decimal_value(y).sqrt()
    else:
        numerator = decimal_value(y - x*x) / (
            decimal_value(y).sqrt() + decimal_value(-x)
        )

    divisor = (
        decimal_value(a) + decimal_value(b).sqrt()
    ) + decimal_value(c).sqrt()
    need(divisor > 0)
    result = numerator / divisor
    return -result if direction < 0 else result


def dimension_row(n, point, overlap):
    need(set(point) == {"n", "moments"})
    need(type(point["n"]) is int and point["n"] == n)
    moments = point["moments"]
    need(set(moments) == {"vac", "J", "T"})

    vacuum = reduce_channel(n, "vac", moments["vac"])
    current = reduce_channel(n, "J", moments["J"])
    tensor = reduce_channel(n, "T", moments["T"])

    scalar_pencil, scalar_moments, scalar_gap = overlap
    identical(moments["vac"], scalar_moments)
    need(vacuum == scalar_pencil)

    s_bounds = gap_bounds(vacuum)
    j2_bounds = lower_difference_bounds(current, vacuum)
    t1_bounds = single(tensor.first - vacuum.first)
    j1_bounds = single(current.first - vacuum.first)

    with localcontext(Context(prec=90, rounding=ROUND_HALF_EVEN)):
        s = decimal_value(vacuum.gap2).sqrt() if vacuum.rank == 2 else None
        j2 = serialized_lower_difference(current, vacuum)
        t1 = decimal_value(tensor.first - vacuum.first)
        j1 = decimal_value(current.first - vacuum.first)
        gap_text = [
            root_text(x) if x is not None else ""
            for x in (s, j2, t1, j1)
        ]

    need(gap_text[0] == scalar_gap)
    bounds = [s_bounds, j2_bounds, t1_bounds, j1_bounds]
    for text, interval in zip(gap_text, bounds):
        check_number(text, interval)

    flags = []
    derived = []
    derived_bounds = []

    with localcontext(Context(prec=80, rounding=ROUND_HALF_EVEN)):
        for reference, interval, factor in (
            (j2, j2_bounds, 2),
            (t1, t1_bounds, 3),
            (j1, j1_bounds, 2),
        ):
            if s_bounds is None:
                status = "MISSING_S"
            elif interval is None:
                status = "MISSING_SCALE"
            elif not positive(interval):
                status = "NONPOSITIVE_SCALE"
            else:
                status = "CONDITIONAL"
            flags.append(status)

            if status == "CONDITIONAL":
                need(s is not None and reference is not None and reference > 0)
                value = str(factor * s / reference)
                reference_bounds = quotient(s_bounds, interval, Q(factor))
            else:
                value = ""
                reference_bounds = None
            derived.append(value)
            derived_bounds.append(reference_bounds)

        for denominator, interval in ((j2, j2_bounds), (j1, j1_bounds)):
            if positive(t1_bounds) and positive(interval):
                value = str(2*t1 / (3*denominator))
                reference_bounds = quotient(t1_bounds, interval, Q(2, 3))
            else:
                value = ""
                reference_bounds = None
            derived.append(value)
            derived_bounds.append(reference_bounds)

    for text, interval in zip(derived, derived_bounds):
        check_number(text, interval)

    row = [str(n)] + gap_text + derived + flags
    need(len(row) == 13)
    return row


def dimension_rows(payload, overlaps):
    rows = []
    seen = set()
    for index, stage in enumerate(STAGES):
        key = stage[3]
        sizes = CALIBRATION_GROUPS[index]
        raw = payload["moments/" + key + ".json"]
        doc = decode_json(raw)
        need(canonical(doc) == raw)
        need(set(doc) == {"schema", "source", "points"})
        need(doc["schema"] == "so3-ritz-selected-moments/1")
        need(doc["source"] == key)
        points = doc["points"]
        need(type(points) is list and len(points) == len(sizes))

        for n, point in zip(sizes, points):
            need(n in overlaps and n not in seen)
            seen.add(n)
            rows.append(dimension_row(n, point, overlaps[n]))

    need(len(rows) == len(seen) == 19)
    need([int(r[0]) for r in rows] == CALIBRATION_SIZES)
    need(seen == set(CALIBRATION_SIZES))
    return rows


def verify_csv(data, header, rows):
    # These schemas contain only numbers, fixed flags and empty cells.
    # Matching all bytes also checks BOM, column order, precision and blanks.
    width = len(header.split(","))
    for row in rows:
        need(len(row) == width)
        need(all(
            type(x) is str and not any(c in x for c in ',\r\n"')
            for x in row
        ))
    expected = header + "\n" + "".join(",".join(r) + "\n" for r in rows)
    need(data == expected.encode("utf-8-sig"))


def markdown_line(cells):
    return "| " + " | ".join(cells) + " |"


def verify_markdown(payload, rows, scalar):
    name = "report.md" if scalar else "dimensions.md"
    stem = "scalar" if scalar else "dimensions"
    text = payload[name].decode("utf-8")
    lines = text.splitlines()
    actual = [line for line in lines if "|" in line]
    need(text.count("](" + stem + ".png)") == 1)
    need(text.count("](" + stem + ".pdf)") == 1)
    need(text.count("](" + stem + ".csv)") == 1)
    need(text.count("](sources.json)") == 1)

    def display(v):
        if not v:
            return "缺根" if scalar else "—"
        return format(D(v), ".9f" if scalar else ".7f")

    selected, = [row for row in rows if row[0] == "12"]
    with localcontext(Context(prec=80, rounding=ROUND_HALF_EVEN)):
        if scalar:
            expected = [
                "| N | 秩 | E₋ | E₊ | S₂ | 2σ | S₂ / [2√(2N)] |",
                "|---:" * 7 + "|",
            ]
            for row in rows:
                expected.append(markdown_line(
                    row[:2] + [display(v) for v in row[3:8]]
                ))
            if selected[5]:
                lead = (
                    "N = 12 的两列标量根间距为 **"
                    + display(selected[5]) + " V₀**。"
                    + "同一试探真空给出的下界为 **"
                    + display(selected[6]) + " V₀**。"
                )
            else:
                lead = "N = 12 缺少可报告的两列标量根。"
            need([
                line for line in lines
                if "**" in line or line.startswith("N = ")
            ] == [lead])
        else:
            expected = [
                "| N | Δ̂S（J₂） | Δ̂S（T₁） | Δ̂S（J₁） | 2t₁/(3j₂) | 2t₁/(3j₁) |",
                "|---:" * 6 + "|",
            ]
            for row in rows:
                expected.append(markdown_line(
                    [row[0]] + [display(v) for v in row[5:10]]
                ))
            expected.extend([
                "| N | s | j₂ | t₁ | j₁ |",
                "|---:" * 5 + "|",
            ])
            for row in rows:
                expected.append(markdown_line(
                    [row[0]] + [display(v) for v in row[1:5]]
                ))
            need(re.findall(r"\*\*([^*\n]+)\*\*", text) == [
                "N = 12", display(selected[5]),
                display(selected[6]), display(selected[8]),
            ])

    need(actual == expected)


def decode_png(data, width, height):
    """Validate chunk checksums and reconstruct the RGB/RGBA scanlines."""
    need(data[:8] == b"\x89PNG\r\n\x1a\n")
    pos = 8
    channels = None
    compressed = bytearray()
    ended = False
    idat_seen = False
    idat_closed = False

    while pos < len(data):
        need(pos + 12 <= len(data))
        size = struct.unpack_from(">I", data, pos)[0]
        kind = data[pos+4:pos+8]
        end = pos + 12 + size
        need(end <= len(data))
        body = data[pos+8:pos+8+size]
        crc = struct.unpack_from(">I", data, pos+8+size)[0]
        need((zlib.crc32(kind + body) & 0xffffffff) == crc)
        if channels is None:
            need(kind == b"IHDR" and size == 13)
            w, h, depth, color, compression, filtering, interlace = (
                struct.unpack(">IIBBBBB", body)
            )
            need((w, h) == (width, height))
            need(depth == 8 and color in (2, 6))
            need(compression == filtering == interlace == 0)
            channels = 3 if color == 2 else 4
        elif kind == b"IDAT":
            need(not idat_closed)
            idat_seen = True
            compressed.extend(body)
        elif kind == b"IEND":
            need(size == 0 and idat_seen and end == len(data))
            ended = True
        else:
            need(kind != b"IHDR")
            need(kind == b"PLTE" or (kind[0] & 32) != 0)
            if idat_seen:
                idat_closed = True
        pos = end

    need(ended and channels is not None)
    stride = width * channels
    expected = height * (stride + 1)
    inflater = zlib.decompressobj()
    pixels = inflater.decompress(bytes(compressed), expected + 1)
    need(len(pixels) == expected)
    need(inflater.eof and not inflater.unused_data and not inflater.unconsumed_tail)

    image = []
    prior = bytearray(stride)
    pos = 0
    for _ in range(height):
        mode = pixels[pos]
        row = bytearray(pixels[pos+1:pos+1+stride])
        pos += stride + 1
        need(mode in (0, 1, 2, 3, 4))

        if mode == 1:
            for i in range(channels, stride):
                row[i] = (row[i] + row[i-channels]) & 255
        elif mode == 2:
            row = bytearray((x+y) & 255 for x, y in zip(row, prior))
        elif mode in (3, 4):
            for i in range(stride):
                left = row[i-channels] if i >= channels else 0
                above = prior[i]
                if mode == 3:
                    prediction = (left + above) // 2
                else:
                    diagonal = prior[i-channels] if i >= channels else 0
                    p = left + above - diagonal
                    da = abs(p-left)
                    db = abs(p-above)
                    dc = abs(p-diagonal)
                    prediction = (
                        left if da <= db and da <= dc
                        else above if db <= dc
                        else diagonal
                    )
                row[i] = (row[i] + prediction) & 255
        image.append(row)
        prior = row
    return image, channels


def raster_hit(image, channels, x, y, color, radius):
    ix, iy = round(x), round(y)
    width = len(image[0]) // channels
    height = len(image)
    target = bytes.fromhex(color)
    for j in range(max(0, iy-radius), min(height, iy+radius+1)):
        scan = image[j]
        for i in range(max(0, ix-radius), min(width, ix+radius+1)):
            offset = i * channels
            if scan[offset:offset+3] == target:
                if channels == 3 or scan[offset+3] == 255:
                    return True
    return False


def pdf_marker_groups(data, width, height):
    need(data.startswith(b"%PDF-"))
    need(len(re.findall(rb"/Type\s*/Page\b", data)) == 1)

    box, = re.findall(rb"/MediaBox\s*\[([^]]+)\]", data)
    actual = [D(x) for x in box.decode("ascii").split()]
    expected = [D(0), D(0), D(width)*D("0.36"), D(height)*D("0.36")]
    need(len(actual) == 4)
    need(all(abs(x-y) <= D("1e-8") for x, y in zip(actual, expected)))

    end = re.search(rb"startxref\s+([0-9]+)\s+%%EOF\s*\Z", data)
    need(end is not None)
    offset = int(end.group(1))
    need(0 <= offset < len(data) and data[offset:].startswith(b"xref"))

    content_id, = re.findall(rb"/Contents\s+([0-9]+)\s+0\s+R\b", data)
    page_obj = re.search(
        rb"(?m)^" + content_id
        + rb"\s+0\s+obj\s*<<([^>]*)>>\s*stream\r?\n",
        data,
    )
    need(page_obj is not None and b"/FlateDecode" in page_obj.group(1))
    inflater = zlib.decompressobj()
    content = inflater.decompress(data[page_obj.end():], 32 * 1024**2)
    need(inflater.eof and not inflater.unconsumed_tail)
    need(inflater.unused_data.startswith((b"\nendstream", b"\r\nendstream")))

    number = rb"([-+]?(?:[0-9]*\.)?[0-9]+(?:[Ee][-+]?[0-9]+)?)"
    pattern = (
        rb"1\s+0\s+0\s+1\s+" + number + rb"\s+" + number
        + rb"\s+cm\s+/M([0-9]+)\s+Do\b"
    )
    events = re.findall(pattern, content)
    need(len(events) == len(re.findall(rb"/M[0-9]+\s+Do\b", content)))

    groups = {}
    for dx, dy, name in events:
        track = groups.setdefault(name, [])
        x, y = track[-1] if track else (0.0, 0.0)
        x += float(dx)
        y += float(dy)
        need(math.isfinite(x) and math.isfinite(y))
        track.append((x, y))
    return [track for track in groups.values() if len(track) >= 3]


def verify_charts(payload, manifest, rows, scalar):
    stem = "scalar" if scalar else "dimensions"
    width, height = (2200, 1000) if scalar else (2280, 1080)
    plot = manifest["plot"]
    version = plot["matplotlib"]
    need(type(version) is str and re.fullmatch(
        r"[0-9]+\.[0-9]+(?:\.[0-9]+)?[a-zA-Z0-9.+_-]*", version
    ) is not None)

    image, channels = decode_png(payload[stem + ".png"], width, height)
    actual = pdf_marker_groups(payload[stem + ".pdf"], width, height)
    expected = []
    counts = {}

    for panel in (0, 1):
        if scalar:
            subset = [r for r in rows if panel or int(r[0]) <= 17]
            columns = (7,) if panel else (5, 6)
            span = (0.975 - 0.078) / 2.28
            left = 0.078 + panel * 1.28 * span
            bottom, vertical = 0.205, 0.525
            colors = {5: "00689F", 6: "A4431E", 7: "00689F", -1: "172E43"}
            radii = {5: 6, 6: 14, 7: 5, -1: 8}
        else:
            subset = rows
            columns = (8, 9) if panel else (5, 6, 7)
            span = (0.973 - 0.078) / 2.265
            left = 0.078 + panel * 1.265 * span
            bottom, vertical = 0.22, 0.43
            colors = {
                5: "00649B", 6: "AE461D", 7: "136D60",
                8: "00649B", 9: "136D60", -1: "142E42",
            }
            radii = {5: 5, 6: 10, 7: 13, 8: 5, 9: 13, -1: 7}

        values = [
            float(r[col]) for r in subset for col in columns if r[col]
        ]
        need(all(math.isfinite(v) and v >= 0 for v in values))
        largest = max([1.0] + values)
        missing = {
            int(r[0]) for r in subset if any(not r[col] for col in columns)
        }

        for col in columns + (-1,):
            track = []
            for row in subset:
                n = int(row[0])
                if col == -1:
                    if n not in missing:
                        continue
                    fy = 0.035 if scalar else 0.043
                else:
                    if not row[col]:
                        continue
                    value = float(row[col])
                    if scalar and panel:
                        fy = value / (1.1 * largest)
                    elif scalar:
                        fy = (value / largest + 0.125) / 1.225
                    else:
                        need(value > 0)
                        fy = (value / largest + 0.127) / 1.257

                if scalar and panel:
                    fx = math.log2(n / 1.68) / math.log2(1225 / 1.68)
                elif scalar:
                    fx = (n - 1.35) / 16.30
                else:
                    fx = (n - 1) / 32

                need(0 <= fx <= 1 and 0 <= fy <= 1)
                x = width * (left + fx * span)
                y = height * (bottom + fy * vertical)
                track.append((0.36*x, 0.36*y))
                need(raster_hit(
                    image, channels, x, height-y, colors[col], radii[col]
                ))

            if not scalar and col != -1:
                counts[str(col)] = len(track)
            # Matplotlib can inline short paths instead of using marker
            # objects. Their visible positions are checked in the PNG.
            if len(track) >= 3:
                expected.append(track)

    need(len(actual) == len(expected) and len(expected) > 0)
    for found, wanted in zip(actual, expected):
        need(len(found) == len(wanted))
        for (x, y), (a, b) in zip(found, wanted):
            need(math.hypot(x-a, y-b) <= 1e-6)

    if scalar:
        identical(plot, {
            "matplotlib": version,
            "pixels": [width, height],
            "x_scale": ["linear", "log2"],
            "first_panel_max_n": 17,
        })
    else:
        identical(plot, {
            "matplotlib": version,
            "pixels": [width, height],
            "counts": counts,
            "pdf_coordinates": sum(len(track) for track in expected),
        })


def verify_release():
    need(sys.version_info >= (3, 8))
    need(sys.flags.isolated and sys.dont_write_bytecode)
    need(len(SCALAR_SIZES) == len(set(SCALAR_SIZES)) == 38)
    need(len(CALIBRATION_SIZES) == len(set(CALIBRATION_SIZES)) == 19)
    need(set(CALIBRATION_SIZES) <= set(SCALAR_SIZES))

    scalar_sources, dimension_sources, fixed = source_digests()
    proof_hashes, evidence = verify_proofs(fixed)

    scalar, scalar_manifest, scalar_jobs = publication(
        True, scalar_sources, proof_hashes, evidence
    )
    dimensions, dimension_manifest, dimension_jobs = publication(
        False, dimension_sources, proof_hashes, evidence
    )

    need(scalar_jobs.isdisjoint(dimension_jobs))
    identical(scalar_manifest["proofs"], dimension_manifest["proofs"])

    s_rows, overlaps = scalar_rows(scalar)
    d_rows = dimension_rows(dimensions, overlaps)

    verify_csv(scalar["scalar.csv"], SCALAR_HEADER, s_rows)
    verify_csv(dimensions["dimensions.csv"], DIMENSION_HEADER, d_rows)
    verify_markdown(scalar, s_rows, True)
    verify_markdown(dimensions, d_rows, False)
    verify_charts(scalar, scalar_manifest, s_rows, True)
    verify_charts(dimensions, dimension_manifest, d_rows, False)

    need(len(s_rows) == 38 and len(d_rows) == 19)
    return len(s_rows), len(d_rows), len(proof_hashes)


def failure_line(exc):
    # Return only a line in this script. Never format an exception,
    # traceback, filename, local variable, data field or offending value.
    line = 0
    tb = exc.__traceback__
    while tb is not None:
        frame = tb.tb_frame
        if (
            frame.f_globals is globals()
            and frame.f_code not in (need.__code__, identical.__code__)
        ):
            line = tb.tb_lineno
        tb = tb.tb_next
    return line


if __name__ == "__main__":
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                with localcontext(Context(prec=100, rounding=ROUND_HALF_EVEN)):
                    scalar_count, calibration_count, proof_count = verify_release()
    except BaseException as exc:
        print(type(exc).__name__, failure_line(exc), flush=True)
        raise SystemExit(1) from None

    print(
        "PASS",
        "scalar=" + str(scalar_count),
        "calibration=" + str(calibration_count),
        "proofs=" + str(proof_count),
        "archives=2",
        flush=True,
    )
