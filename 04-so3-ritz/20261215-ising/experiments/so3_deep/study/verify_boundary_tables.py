"""Independent post-release verification of boundary1 summary tables.

Run from the repository root after successful verify_extra.py authentication:
    python -I -B -S experiments/so3_deep/study/verify_boundary_tables.py boundary1 <authenticated-archive-sha256>

Reconstruct every published cell from authenticated raw audit JSON.
The upstream gates authenticate the numerical solves and Galerkin defects.
Their recorded GALERKIN flags are checked for placement and exact transfer.

Source-only development. No execution or real-data verification performed.
"""

import csv
import hashlib
import io
import json
import math
from fractions import Fraction as Q
import sys
import warnings
import zipfile
from collections import namedtuple
from pathlib import Path


ROOT = Path.cwd()
HOME = "experiments/so3_deep/boundary/"
FOLDER = ROOT / "scratch/so3_boundary/boundary1"
TITLE = "Boundary-results.zip"

GROUPS = (
    ("zc_check2", "zcverify", [3, 4]),
    ("zd_check1", "zdverify", [5, 6]),
    ("ze_check1", "zeverify", [7, 8]),
    ("zf_check1", "zfverify", [9, 10, 11, 12]),
)
CUTS = (1e-8, 1e-7, 1e-9)
MODES = ("parent", "inside", "outside", "total", "split")
CAPS = ("base", "plus2", "full")
SERIES = MODES + ("common",) + CAPS
VALUES = ("s", "j", "t", "DeltaS_J", "DeltaS_T", "ratio")
SUMMARY = VALUES[:5] + ("flags",)
CHANGES = ("E0", "ES", "EJ", "ET") + VALUES[:5]
PAIRS = (
    ("parent", "inside"),
    ("parent", "outside"),
    ("parent", "total"),
    ("parent", "split"),
    ("inside", "split"),
)

Trial = namedtuple("Trial", """
    N series depth cut leg E0 ES EJ ET s j t DeltaS_J DeltaS_T ratio
    rank_S added_S rank_J added_J rank_T added_T
    variance_0 variance_S variance_J variance_T flags sensitivity
""")

MAIN_HEADER = ["N"] + [
    name + "_" + field for name in SERIES for field in SUMMARY
]
EFFECT_HEADER = (
    ["N", "before", "after"] + ["change_" + k for k in CHANGES]
    + ["ES_term", "EJ_term", "E0_term", "before_flags", "after_flags"]
)
COUNTS = {
    "all.csv": 972,
    "main.csv": 10,
    "effects.csv": 50,
    "explicit.csv": 18,
}


def require(condition):
    if not condition:
        raise ValueError()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(
        obj, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode("ascii")


def parse(data):
    def unique(pairs):
        obj = dict(pairs)
        require(len(obj) == len(pairs))
        return obj

    obj = json.loads(data.decode("utf-8"), object_pairs_hook=unique)
    canonical(obj)
    return obj


def read(path):
    require(path.is_file() and path.resolve(strict=True) == path)
    return path.read_bytes()


def vector(values, size):
    require(type(values) is list and len(values) == size)
    require(all(type(x) is float and math.isfinite(x) for x in values))


def grid(n):
    # Nested modes have no raw depth or kind. Their published depth is 8.
    # "total" adds I+O together. "split" adds I and subsequently O.
    # Common and explicit scans are direct solves with an actual depth.
    for leg in (0, 1):
        for cut in CUTS:
            for mode in MODES:
                yield mode, 8, cut, leg
        if n >= 8:
            for cut in CUTS:
                for depth in range(1, 9):
                    yield "common", depth, cut, leg
    if n <= 8:
        for kind in CAPS:
            for cut in CUTS:
                for depth in range(1, 9):
                    yield kind, depth, cut, None


def validate_channel(n, key, sector, rows):
    name, depth, cut, leg = key
    nested = name in MODES
    ch = rows[key]["channels"][sector]
    require(set(ch) == {
        "rank", "added", "energy", "variance", "coeff", "flags", "metrics"
    })
    take = 2 if sector == "S" else 1
    width = (n - 1) // 2 if sector == "S" else 1
    if name == "common":
        width = min(3, width)

    blocks = 2 if name == "split" else int(name in MODES[1:4])
    metrics = ch["metrics"]
    require(type(metrics) is list and len(metrics) == blocks + 1)
    retained, flags = [], []

    for i, metric in enumerate(metrics):
        require(set(metric) == {"bound", "values"})
        bound, eigen = metric["bound"], metric["values"]
        require(type(bound) is float and math.isfinite(bound) and bound > 0)
        vector(eigen, take if i else depth * width)
        require(eigen == sorted(eigen))
        if i == 0:
            require(bound == eigen[-1] * (CUTS[0] if nested else cut))
        else:
            # The unprojected addition scale is authenticated upstream.
            require(bound >= cut)
        count = sum(x > bound for x in eigen)
        retained.append(count)
        if any(abs(x - bound) <= 0.01 * bound for x in eigen):
            flags.append(f"METRIC_EDGE_{i}")
        if i and count < take:
            flags.append(f"DEFLATED_{i - 1}")

    require(retained[0] > 0)
    require(type(ch["rank"]) is int and ch["rank"] == sum(retained))
    require(canonical(ch["added"]) == canonical(retained[1:]))
    count = min(take, ch["rank"])
    energy, variance = ch["energy"], ch["variance"]
    vector(energy, count)
    require(energy == sorted(energy))
    if nested:
        require(variance is None)
    else:
        vector(variance, count)

    recorded = ch["flags"]
    require(type(recorded) is list and all(type(f) is str for f in recorded))
    if count < take:
        flags.append("MISSING")
    for i in range(count):
        gal = f"GALERKIN_{i}"
        if gal in recorded:
            flags.append(gal)
        if not nested and variance[i] < 0:
            tag = "NEGATIVE_K_" if variance[i] < -1e-7 else "ROUNDING_K_"
            flags.append(tag + str(i))

    if nested and name != "parent":
        parent = rows["parent", 8, cut, leg]["channels"][sector]
        require(retained[0] == parent["rank"])
        previous = parent
        if name == "split":
            previous = rows["inside", 8, cut, leg]["channels"][sector]
            require(previous["added"] == retained[1:2])
            require(ch["rank"] == previous["rank"] + retained[-1])

        for i, old in enumerate(previous["energy"]):
            require(energy[i] <= old + 1e-6)
            if energy[i] > old + 1e-8:
                flags.append(f"UP_ROUNDOFF_{i}")

        # Split must also satisfy the direct parent comparison.
        for i, old in enumerate(parent["energy"]):
            require(energy[i] <= old + 1e-6)
            if energy[i] > old + 1e-8:
                require(f"UP_ROUNDOFF_{i}" in flags)

    elif not nested and depth > 1:
        old = rows[name, depth - 1, cut, leg]["channels"][sector]["energy"]
        for i, (x, y) in enumerate(zip(energy, old)):
            if x > y + 1e-7:
                flags.append(f"NONNESTED_{i}")

    require(recorded == flags)
    return [sector + "_" + f for f in flags]


def changed(x, y):
    if x is None or y is None:
        return x is not y
    return abs(x - y) >= 1e-6 * max(1.0, abs(x), abs(y))


def sensitivity(base, current):
    flags = []
    for sector in "SJT":
        a, b = (r["channels"][sector] for r in (base, current))
        if (a["rank"], a["added"]) != (b["rank"], b["added"]):
            flags.append(sector + "_RANK")
        for field, code in (("energy", "E"), ("variance", "K")):
            for i, (x, y) in enumerate(zip(a[field] or [], b[field] or [])):
                if changed(x, y):
                    flags.append(f"{sector}_{code}_{i}")
    for field in VALUES:
        if changed(base["estimates"][field], current["estimates"][field]):
            flags.append(field)
    return flags


def trial(n, key, rows):
    name, depth, cut, leg = key
    raw = rows[key]
    channels = raw["channels"]
    require(set(channels) == set("SJT"))

    flags, ranks, variances = [], [], []
    for sector in "SJT":
        flags.extend(validate_channel(n, key, sector, rows))
        ch = channels[sector]
        ranks.extend((ch["rank"], "|".join(map(str, ch["added"]))))
        v = ch["variance"] or []
        size = 2 if sector == "S" else 1
        variances.extend(v + [None] * (size - len(v)))

    scalar = channels["S"]["energy"]
    e0 = scalar[0]
    es = scalar[1] if len(scalar) == 2 else None
    ej = channels["J"]["energy"][0]
    et = channels["T"]["energy"][0]
    s = None if es is None else es - e0
    j, t = ej - e0, et - e0

    for sector, gap in zip("SJT", (s, j, t)):
        if gap is None or gap <= 0:
            flags.append(sector + "_GAP")

    valid = s is not None and s > 0
    dj = 2 * s / j if valid and j > 0 else None
    dt = 3 * s / t if valid and t > 0 else None
    ratio = 2 * t / (3 * j) if j > 0 and t > 0 else None
    values = (s, j, t, dj, dt, ratio)
    estimates = dict(zip(VALUES, values))
    estimates.update(n=n, vacuum=e0, flags=flags)
    require(canonical(raw["estimates"]) == canonical(estimates))

    if None not in (dj, dt, ratio):
        require(math.isclose(dt * ratio, dj, rel_tol=1e-12, abs_tol=1e-12))

    reference = rows[name, depth, CUTS[0], None if leg is None else 0]
    diagnostic = sensitivity(reference, raw)
    require(raw["sensitivity"] == diagnostic)

    return Trial(
        n, name, depth, cut, leg, e0, es, ej, et,
        *values, *ranks, *variances, "|".join(flags), "|".join(diagnostic)
    )


def effect(before, after):
    delta = {}
    for field in CHANGES:
        x, y = getattr(before, field), getattr(after, field)
        delta[field] = None if x is None or y is None else y - x

    terms = (None, None, None)
    if delta["DeltaS_J"] is not None:
        d, denominator = before.DeltaS_J, after.j
        require(denominator > 0)
        terms = (
            2 * delta["ES"] / denominator,
            -d * delta["EJ"] / denominator,
            (d - 2) * delta["E0"] / denominator,
        )
        # Reconstruct the identity in Q, then bound each term separately.
        def gaps(t):
            return Q(t.ES)-Q(t.E0), Q(t.EJ)-Q(t.E0)
        sb,jb=gaps(before)
        sa,ja=gaps(after)
        ideal=2*(sa*jb-sb*ja)/(ja*jb)
        exact=(2*(Q(after.ES)-Q(before.ES))/ja,
               -2*sb*(Q(after.EJ)-Q(before.EJ))/(jb*ja),
               2*(sb-jb)*(Q(after.E0)-Q(before.E0))/(jb*ja))
        require(sum(exact)==ideal)
        e=Q(1,1<<48)
        for i,(est,ref) in enumerate(zip(terms,exact)):
            allow=e*abs(ref)
            if i==2:
                allow+=e*(2+abs(2*sb/jb))*abs(Q(after.E0)-Q(before.E0))/ja
            require(abs(Q(est)-ref)<=allow)
        require(abs(Q(delta["DeltaS_J"])-ideal)<=e*(abs(2*sb/jb)+abs(2*sa/ja)))

    return (
        before.N, before.series, after.series,
        *(delta[k] for k in CHANGES), *terms,
        before.flags, after.flags
    )


def reconstruct(assessments):
    tables = {
        "all.csv": [Trial._fields],
        "main.csv": [MAIN_HEADER],
        "effects.csv": [EFFECT_HEADER],
        "explicit.csv": [Trial._fields],
    }
    require(canonical([a["n"] for a in assessments]) == canonical(list(range(3, 13))))

    for assessment in assessments:
        n = assessment["n"]
        keys = list(grid(n))
        raw = assessment["rows"]
        expected = 102 if n < 8 else 150 if n == 8 else 78
        require(type(raw) is list and len(raw) == len(keys) == expected)
        require(len(set(keys)) == expected)

        rows = {}
        for key, r in zip(keys, raw):
            name, depth, cut, leg = key
            identity = {"cut": cut, "leg": leg}
            if name in MODES:
                identity["mode"] = name
            else:
                identity.update(kind=name, depth=depth)
            require(set(r) == set(identity) | {
                "channels", "estimates", "sensitivity"
            })
            require(canonical({k: r[k] for k in identity}) == canonical(identity))
            require(key not in rows)
            rows[key] = r

        records = {k: trial(n, k, rows) for k in keys}
        tables["all.csv"].extend(records.values())

        available = MODES + (("common",) if n >= 8 else ())
        if n <= 8:
            available += CAPS
        focus = {
            name: records[name, 8, CUTS[0], None if name in CAPS else 0]
            for name in available
        }

        main = [n]
        for name in SERIES:
            main.extend(
                getattr(focus[name], field) if name in focus else None
                for field in SUMMARY
            )
        tables["main.csv"].append(main)
        tables["effects.csv"].extend(effect(focus[a], focus[b]) for a, b in PAIRS)
        if n <= 8:
            tables["explicit.csv"].extend(focus[name] for name in CAPS)

    return tables


def encode_table(rows, count):
    require(len(rows) == count + 1)
    header = rows[0]
    require(len(header) == len(set(header)))
    output = io.StringIO(newline="")
    writer = csv.writer(output, lineterminator="\n")
    for row in rows:
        require(len(row) == len(header))
        require(all(type(x) is not float or math.isfinite(x) for x in row))
        writer.writerow(row)
    return output.getvalue().encode("utf-8-sig")


def verify():
    require(len(sys.argv)==3 and sys.argv[1]=="boundary1")
    require(__debug__ and sys.flags.isolated and sys.flags.no_site
            and sys.dont_write_bytecode)
    require(Path(__file__).resolve().parents[3] == ROOT)
    require(FOLDER.resolve(strict=True) == FOLDER)
    require({p.name for p in FOLDER.iterdir()} == set(COUNTS) | {TITLE})

    receipt_path = ROOT / HOME / "boundary1.json"
    stamp = read(receipt_path)
    archive = read(FOLDER / TITLE)
    digest = sha(archive)
    require(digest == sys.argv[2])

    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        names = z.namelist()
        require(names == sorted(set(names)))
        require(all(m.orig_filename == m.filename and not m.is_dir()
                    for m in z.infolist()))
        manifest = z.read("sources.json")
        receipt = dict(
            schema="so3-summary-receipt/1", ticket="boundary1",
            study="boundary", archive=TITLE, sha256=digest,
            sources=sha(manifest), count=len(names)
        )
        require(canonical(parse(stamp)) == canonical(receipt))

        index = parse(manifest)
        require(index["schema"] == "so3-summary-tables/1")
        require(index["family"] == "boundary")
        files = index["files"]
        require(set(names) == set(files) | {"sources.json"})
        require({k for k in files if k.endswith(".csv")} == set(COUNTS))

        def member(name):
            data = z.read(name)
            require(sha(data) == files[name])
            return data

        assessments, groups, raw_names = [], [], set()
        for stage, label, sizes in GROUPS:
            proof_name = "proofs/" + stage + ".json"
            proof_bytes = member("evidence/" + proof_name)
            proof = parse(proof_bytes)
            require(proof["verified"] is True and proof["stage"] == stage)
            require(index["sources"][HOME + proof_name] == sha(proof_bytes))

            checker = HOME + "check_nested.py"
            nested = parse(member("evidence/proofs/nested_" + stage + ".json"))
            expected_nested = dict(
                stage=stage, nested_replay=True, sizes=sizes,
                sources={HOME + proof_name: sha(proof_bytes),
                         checker: index["sources"][checker]}
            )
            require(canonical(nested) == canonical(expected_nested))

            jobs = proof["jobs"]
            require(label in jobs)
            for job, evidence in jobs.items():
                path = "raw/" + job + ".json"
                require(path not in raw_names)
                raw_names.add(path)
                require(files[path] == evidence["sha256"])

            audit = parse(member("raw/" + label + ".json"))
            require(audit["schema"] == "so3-boundary-audit/1")
            require(audit["verified"] is True)
            require(audit["inputs"] == {
                job: ev["sha256"] for job, ev in jobs.items() if job != label
            })
            require(canonical(audit["sizes"]) == canonical(sizes))
            batch = audit["assessments"]
            require(canonical([a["n"] for a in batch]) == canonical(sizes))
            calibration = sha(canonical(batch))
            require(calibration == audit["calibration"] == proof["calibration"])
            groups.append(dict(stage=stage, raw=label, sizes=sizes,
                               calibration=calibration))
            assessments.extend(batch)

        require({p for p in files if p.startswith("raw/")} == raw_names)
        require(canonical(index["groups"]) == canonical(groups))

        tables = reconstruct(assessments)
        require(set(tables) == set(COUNTS))
        for name, count in COUNTS.items():
            expected = encode_table(tables[name], count)
            # Exact bytes enforce every cell, blank, key, header and row order.
            require(expected == member(name) == read(FOLDER / name))

    require(read(receipt_path) == stamp)
    require(sha(read(FOLDER / TITLE)) == digest)
    return digest


if __name__ == "__main__":
    try:
        warnings.simplefilter("ignore")
        result = verify()
    except BaseException as exc:
        lines=[]
        tb=exc.__traceback__
        while tb:
            if tb.tb_frame.f_globals is globals():
                lines.append(tb.tb_lineno)
            tb=tb.tb_next
        print("BLOCKED",type(exc).__name__,*lines)
        sys.exit(1)
    print("PASS all=972 main=10 effects=50 explicit=18 sha256=" + result)
