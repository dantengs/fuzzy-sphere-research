"""Independent, read-only SO(3) Block V2 publication verifier.

Usage: python -I -B verifier.py block1

Requires NumPy and Pillow. Uses no project imports, subprocesses or network.
Trust roots are the approved worktree receipts and the fixed pins below.
Reconstructs projected spectra, not the underlying many-body contractions.
Earlier archives remain unopened. Their ZIP digests are receipt-bound.
Figure checks cover numerical coordinates and basic container integrity.
Prepared from source specifications only. Not executed by the author.
"""

import contextlib
import csv
import hashlib
import io
import json
import math
import os
import re
import stat
import sys
import warnings
import zipfile
from decimal import Context, Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

BASE = Path("experiments/so3_deep")
PREFIX = BASE.as_posix() + "/"
ARCHIVE = "Block-results.zip"
SPACES = ("shared2", "pair", "shared1", "all1", "all2")
MARKS = ("J2", "T2", "J1", "T1", "Jblock", "Tblock")
RATIOS = ("T2_over_J2", "T1_over_J1")

WAVES = (
    ("bs_check4", "bs4", [2, 3, 4, 5],
     {"bsp": [2, 3, 4, 5], "bsa": [2, 3, 4, 5]}),
    ("bm_check1", "bm1", [6, 7, 8],
     {"bmp": [6, 7, 8], "bma": [6, 7, 8]}),
    ("bl_check1", "bl1", [9, 10, 11, 12],
     {"blp9": [9, 10], "blp11": [11], "blp12": [12],
      "bla": [9, 10, 11, 12]}),
)

FIXED = {
    "proofs/bs_check4.json":
        "ffc704f1b50a1e906fd3cad44304f833ab99fa98dc72c06a6c9e5779e2b0edd4",
    "proofs/bm_check1.json":
        "7d0e172a422b19364dafcc2b51344f1bb6c25d6f476c50802eda07c3796c390d",
    "portable1.json":
        "a709b75e99926cdca6059123d070302b9efd354f759074f497abc309d9bbb191",
    "portable2.json":
        "d68af690476eb67f52d4537d4649a020002af1a696bc7d681f0cf1969e20493a",
}

# Historical evidence is checked by its approved digest only.
HISTORICAL = {
    "repeat.py":
        "289749a92703eff6105b13828b02095fdcf4f2abab99e2f7c098e937ea7aac82",
    "proofs/repeat.json":
        "24a43479d05e5efaae90077f494773773d97f81b9287eeac1d11dc9a68d325b5",
    "failures/bs_check3.json":
        "d561d1ec9b8c4cd34a400427f378d279f60a38cf825af84f1e2fa31460542dee",
    "failures/bs_check3_review.md":
        "349f399f0b255c4308e44351710b1d3372c5aa58e4369a96bdeb7cb18c1938b8",
    "records/bs3.json":
        "c6c9bc4343e9e499d0cf16e694cfdf76d81aeb82baedfe7e0701ff6e5dc58b1c",
}

RELEASE_SHA = "ffd482892b5743b27b2a1382cab403f8ff217066f762143447075428fadc23be"
RUN_SHA = "8b8e0fefb692116119d258bf443bd12a5b77119febef7815899602261c37e5cf"
HEX = re.compile(r"[0-9a-f]{64}")


def require(condition):
    if not condition:
        raise ValueError


def sha(data):
    return hashlib.sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode("ascii")


def pretty(obj):
    return (json.dumps(obj, sort_keys=True, ensure_ascii=False,
                       indent=2, allow_nan=False) + "\n").encode("utf-8")


def parse(data):
    def unique(pairs):
        obj = dict(pairs)
        require(len(obj) == len(pairs))
        return obj

    def finite(s):
        x = float(s)
        require(math.isfinite(x))
        return x

    return json.loads(data.decode("utf-8"), object_pairs_hook=unique,
                      parse_float=finite, parse_constant=lambda _: require(False))


def same(a, b):
    require(canonical(a) == canonical(b))


def checked_path(path, directory=False):
    current = Path()
    require(not path.is_absolute() and ".." not in path.parts)
    for part in path.parts:
        current /= part
        info = current.lstat()
        require(not stat.S_ISLNK(info.st_mode))
        require(not (getattr(info, "st_file_attributes", 0) & 0x400))
        if current != path or directory:
            require(stat.S_ISDIR(info.st_mode))
        else:
            require(stat.S_ISREG(info.st_mode))
    return path


def read(path):
    return checked_path(path).read_bytes()


def members(path):
    return {p.name for p in checked_path(path, True).iterdir()}


def evidence():
    names = set("""
        publish_block.py artifacts.py publication.md plan.md plan.json
        proof.py campaign.py release2.json portable1.json portable2.json
        portable1_job.json portable2_job.json portable.sh portable_check.py
        portable2.sh portable_check2.py
    """.split())
    for stage, _, _, _ in WAVES:
        names.update((f"proofs/{stage}.json", f"reviews/{stage}.json",
                      f"reviews/{stage}.md"))

    data = {name: read(BASE / name) for name in sorted(names)}
    pins = {name: sha(raw) for name, raw in data.items()}
    for name, digest in FIXED.items():
        require(pins[name] == digest)

    plan = parse(data["plan.json"])
    require(plan["schema"] == "so3-block-plan/2")
    proofs = {}
    frozen = None
    for stage, source, ns, jobs in WAVES:
        proof_name = f"proofs/{stage}.json"
        p = parse(data[proof_name])
        approval = parse(data[f"reviews/{stage}.json"])
        require(p["stage"] == approval["stage"] == stage)
        require(p["verified"] is True and approval["cleared"] is True)
        require(approval["proof"] == pins[proof_name])
        require(approval["review_sha256"] == pins[f"reviews/{stage}.md"])
        require(HEX.fullmatch(p["calibration"]))
        require(type(p["roundoff"]) is int and p["roundoff"] >= 0)
        require(set(p["records"]) == {source, stage})
        require(all(HEX.fullmatch(h) for h in p["records"].values()))
        require(all(HEX.fullmatch(h) for h in p["sources"].values()))

        if frozen is None:
            frozen = p["sources"]
        same(p["sources"], frozen)
        require(frozen[PREFIX + "plan.json"] == pins["plan.json"])

        primary = plan["stages"][source]["jobs"]
        audit = plan["stages"][stage]
        require(audit["source"] == source)
        require(set(p["jobs"]) == set(primary) | set(audit["jobs"]))
        for job in p["jobs"].values():
            require(all(HEX.fullmatch(job[k])
                        for k in ("sha256", "receipt", "runtime")))
        selected = {
            k: v["cases"]["sizes"] for k, v in primary.items()
            if v["entry"] == "block_worker"
            and v["cases"]["kind"] in ("pole", "anchor")
        }
        same(selected, jobs)
        for label, sizes in jobs.items():
            kind = "anchor" if label.endswith("a") else "pole"
            same(primary[label]["cases"], {"kind": kind, "sizes": sizes})
        review_job, = audit["jobs"].values()
        same(review_job["cases"]["sizes"], ns)
        proofs[stage] = p

    require(proofs["bs_check4"]["roundoff"] > 0)
    notes = data["reviews/bs_check4.md"].decode("utf-8")
    for name, digest in HISTORICAL.items():
        require(f"`{name}` `{digest}`" in notes)

    release = parse(data["release2.json"])
    require(release["ticket"] == "release2" and release["version"] == "2.0.0")
    require(release["archive"] == RELEASE_SHA)
    require(release["metadata"] ==
            "944afd7146f5e15dd8349c1453cf350a06a82e03dcf816edbc83b37f58dbdc60")
    files = release["files"]
    require(len(files) == 28 and all(HEX.fullmatch(h) for h in files.values()))
    require(files["so3_deep/run.py"] == RUN_SHA)
    require(files["so3_deep/calibrate.py"] == frozen["so3_deep/calibrate.py"])
    for name in files.keys() & frozen.keys():
        require(files[name] == frozen[name])
    for name in ("pairs.py", "projected.py", "ritz.py", "calibrate.py"):
        require(files["so3_deep/" + name] == frozen["so3_deep/" + name])

    portable = []
    for i, jobid in ((1, "29683"), (2, "29718")):
        label = f"portable{i}"
        doc = parse(data[label + ".json"])
        job = parse(data[label + "_job.json"])
        scripts = (["portable.sh", "portable_check.py"] if i == 1
                   else ["portable2.sh", "portable_check2.py"])
        require(doc["schema"] == f"so3-smoke/{i}")
        require(doc["job"] == job["job"] == jobid)
        require(doc["source"] == RELEASE_SHA)
        require(doc["rows"] == 20 and doc["entries"] == 29)
        require(doc["commands"] == i + 1)
        require(job["receipt"] == pins[label + ".json"])
        require(job["state"] == "COMPLETED" and job["exit_code"] == "0:0")
        require(job["against"] == "bs_check4" and job["partition"] == "normal")
        require(job["cpus_per_task"] == 1 and job["node"])
        require(job["directory"] ==
                "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/" + label)
        same(job["source_order"], scripts)
        same(job["sources"], [pins[k] for k in scripts])
        expected = {"calibration", "matrices", "csv", "zip"}
        if i == 2:
            expected |= {"pole_rows", "anchor_points"}
            require(doc["columns"] == 24 and doc["overwrite_refused"] is True)
        require(set(doc["hashes"]) == expected)
        require(all(HEX.fullmatch(x) for x in doc["hashes"].values()))
        portable.append(doc["hashes"])

    sources = {PREFIX + k: v for k, v in {**pins, **HISTORICAL}.items()}
    for name in ("run.py", "calibrate.py"):
        sources["so3_deep/" + name] = files["so3_deep/" + name]
    return sources, proofs, portable


def publication(ticket, sources, proofs):
    folder = Path("scratch/so3_deep") / ticket
    raw_names = {f"raw/{k}.json" for _, _, _, jobs in WAVES for k in jobs}
    public = {"block.md", "estimates.csv", "calibrations.json",
              "block.pdf", "block.png", "block-points.json"}
    names = public | raw_names | {"sources.json"}
    receipt = parse(read(BASE / (ticket + ".json")))
    require(members(folder) == public | {"raw", ARCHIVE, "sources.json"})
    require(members(folder / "raw") == {Path(k).name for k in raw_names})
    archive = read(folder / ARCHIVE)
    manifest_bytes = read(folder / "sources.json")
    same(receipt, dict(schema="so3-publication-receipt/2", ticket=ticket,
                       archive=ARCHIVE, sha256=sha(archive),
                       sources=sha(manifest_bytes), count=len(names)))

    manifest = parse(manifest_bytes)
    require(manifest_bytes == pretty(manifest))
    require(set(manifest) == {"schema", "sources", "files", "groups"})
    require(manifest["schema"] == "so3-publication/2")
    same(manifest["sources"], sources)
    require(set(manifest["files"]) == names - {"sources.json"})
    expected_groups = [
        dict(stage=stage, sizes=ns, raw=sorted(jobs),
             calibration=proofs[stage]["calibration"])
        for stage, _, ns, jobs in WAVES
    ]
    same(manifest["groups"], expected_groups)

    contents = {}
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        require(z.namelist() == sorted(names) and not z.comment)
        for info in z.infolist():
            key = info.filename
            require(info.orig_filename == key and not info.is_dir())
            require(info.compress_type == zipfile.ZIP_DEFLATED)
            require(info.external_attr >> 16 == 0o100644)
            require(not (info.flag_bits & 1))
            raw = manifest_bytes if key == "sources.json" else read(folder / key)
            require(info.file_size == len(raw) and z.read(info) == raw)
            if key != "sources.json":
                require(sha(raw) == manifest["files"][key])
            contents[key] = raw
    return contents


def decimal(s):
    require(type(s) is str)
    x = D(s)
    require(x.is_finite())
    return x


def rational(s):
    require(type(s) is str)
    x = F(s)
    require(str(x) == s)
    return x


def dec(q):
    return D(q.numerator) / D(q.denominator)


def near(a, b, tol=2e-10):
    a, b = np.asarray(a, float), np.asarray(b, float)
    require(a.shape == b.shape)
    require(np.isfinite(a).all() and np.isfinite(b).all())
    require(np.all(np.abs(a - b) <= tol * np.maximum(1.0, np.abs(b))))


def close_decimal(a, b, tol=D("1e-60")):
    if a is None or b is None:
        require(a is b)
    else:
        require(abs(a - b) <= tol * max(1, abs(a), abs(b)))


def tiny(array):
    require(all(abs(x) < F(1, 10**40) for x in array.flat))


def matrices(row, n):
    require(set(row) == {"matrix", "cost", "levels"})
    cost = row["cost"]
    require(set(cost) == {"trace", "accelerated", "reverse", "blocks",
                          "rows", "dense", "packed_bits"})
    require(cost["trace"] == "pole" and cost["accelerated"] is True
            and cost["reverse"] is False)
    require(all(type(cost[k]) is int for k in ("blocks", "rows", "dense",
                                               "packed_bits")))
    require(0 <= cost["dense"] <= cost["blocks"] <= cost["rows"])
    require(cost["blocks"] > 0 and cost["packed_bits"] > 0)

    m = row["matrix"]
    labels = ["A", *(f"X{i}" for i in range(0, n, 2)), "T"]
    d, u = len(labels), 2*n - 1
    require(set(m) == {"n", "columns", "G", "H"})
    require(type(m["n"]) is int and m["n"] == n)
    same(m["columns"], labels + ["D" + x for x in labels])
    g, h = (np.array([[rational(x) for x in r] for r in m[k]], dtype=object)
            for k in ("G", "H"))
    for a in (g, h):
        require(a.shape == (2*d, 2*d) and np.array_equal(a, a.T))
        require(np.array_equal(a[d], -a[1]))
        for i in (0, d):
            require(np.array_equal(a[i+1:i+d-1].sum(axis=0), n*a[i]))
            for j in (0, d):
                require(not any(a[i+d-1, j:j+d-1]))
        af = np.asarray(a, float)
        require(np.linalg.eigvalsh(af)[0] >= -1e-11*max(1, np.linalg.norm(af)))
    require(np.array_equal(g[d:], h[:d] - u*g[:d]))
    require(g[0, 0] == F(6, (n+2)*(n+3)))
    ds = np.array([F(u - 4*i) for i in range(d-2)], dtype=object)
    require(np.array_equal(g[1:d-1, 0], ds * F(2, n+1) * g[0, 0]))
    cov = g[1:d-1, 1:d-1] - np.outer(g[1:d-1, 0], g[0, 1:d-1])/g[0, 0]
    expected = F(6, n*(n+1)) * (np.diag(ds) - np.outer(ds, ds)/sum(ds))
    require(np.array_equal(cov, expected))
    return g, h


def trial_spaces(g):
    # Remove the vacuum and centered contact using the supplied exact metric.
    d = len(g)//2
    unit = np.eye(2*d, dtype=int).astype(object)
    a, t = unit[0], unit[d-1]
    x = unit[1:d-1] - np.outer(g[1:d-1, 0]/g[0, 0], a)
    contact = x[0]
    shared = [a]
    for v in x[1:-1]:
        shared.append(v - ((v @ g @ contact)/(contact @ g @ contact))*contact)
    shared = np.vstack(shared)
    full = unit[:d-1]

    def lift(b):
        return np.vstack((b, np.roll(b, d, axis=1)))

    groups = dict(one=unit[:1], pair=lift(unit[:1]), shared1=shared,
                  shared2=lift(shared), all1=full, all2=lift(full),
                  stress1=t[None, :], stress2=lift(t[None, :]))
    probes = {"vac": a}
    if contact @ g @ contact:
        probes["contact"] = contact
    return groups, probes


def orthogonal_rows(seeds, g, h):
    # Rational congruence elimination determines rank without a float cutoff.
    rows = seeds.copy()
    keep = []
    for i, v in enumerate(rows):
        gv = g @ v
        pivot = v @ gv
        require(pivot >= 0)
        if pivot == 0:
            require(not any(gv) and not any(h @ v))
            continue
        keep.append(i)
        tail = rows[i+1:]
        if len(tail):
            tail -= np.outer((tail @ gv)/pivot, v)
    return rows[keep], seeds[keep]


def spectrum(n, g, h, levels):
    groups, probes = trial_spaces(g)
    k = (n+1)//2
    ranks = dict(one=1, pair=min(2, k), shared1=max(1, k-1),
                 shared2=max(1, 2*k-2), all1=k, all2=2 if n == 3 else 2*k-1,
                 stress1=1, stress2=1 if n < 4 else 2)
    require(set(levels) == set(groups))
    roots = {}
    independent = {}
    for name, seeds in groups.items():
        item = levels[name]
        require(set(item) == {"rank", "roots", "coefficients",
                              "metric_ratio", "weights"})
        q, selected = orthogonal_rows(seeds, g, h)
        r = len(q)
        require(type(item["rank"]) is int and item["rank"] == r == ranks[name])
        metric = np.asarray(selected @ g @ selected.T, float)
        scale = np.sqrt(np.diag(metric))
        ev = np.linalg.eigvalsh(metric/np.outer(scale, scale))
        ratio = ev[0]/ev[-1]
        require(ratio > 1e-9 and decimal(item["metric_ratio"]) > D("1e-9"))
        near(decimal(item["metric_ratio"]), ratio, 1e-11)

        # Independently solve the whitened pencil with LAPACK.
        norms = np.diag(q @ g @ q.T)
        s = np.sqrt(np.asarray(norms, float))
        reduced = np.asarray(q @ h @ q.T, float)/np.outer(s, s)
        eigenvalues, eigenvectors = np.linalg.eigh(reduced)
        submitted = [decimal(x) for x in item["roots"]]
        require(len(submitted) == r and submitted == sorted(submitted))
        require(submitted[0] >= -D("1e-45"))
        near(submitted, eigenvalues)
        roots[name] = submitted
        independent[name] = eigenvalues

        # Check all published states in the original redundant coordinates.
        # Exact rational arithmetic avoids cancellation in null directions.
        c = np.array([[F(decimal(x)) for x in v]
                      for v in item["coefficients"]], dtype=object)
        require(c.shape == (r, len(g)))
        energy = np.array([F(x) for x in submitted], dtype=object)
        cg, ch = c @ g, c @ h
        tiny(cg @ c.T - np.eye(r, dtype=int))
        tiny(ch @ c.T - np.diag(energy))
        tiny(cg - ((cg @ q.T)/norms) @ (q @ g))
        tiny((ch - energy[:, None]*cg) @ q.T)

        wanted = {} if name.startswith("stress") else probes
        require(set(item["weights"]) == set(wanted))
        for key, v in wanted.items():
            norm = v @ g @ v
            reported = np.array([F(decimal(x)) for x in item["weights"][key]],
                                dtype=object)
            require(reported.shape == (r,) and all(x >= 0 for x in reported))
            require(sum(reported) <= 1 + F(1, 10**40))
            tiny(reported - (cg @ v)**2/norm)
            projections = np.asarray(q @ g @ v, float)/s
            weights = (projections @ eigenvectors)**2/float(norm)
            cuts = np.flatnonzero(np.diff(eigenvalues) > 1e-8) + 1
            for cluster in np.split(np.arange(r), cuts):
                near(sum(reported[cluster]), weights[cluster].sum(), 1e-8)

    for small, big in (("one", "pair"), ("pair", "shared2"),
                       ("shared1", "shared2"), ("shared1", "all1"),
                       ("all1", "all2"), ("shared2", "all2"),
                       ("stress1", "stress2")):
        require(all(b <= a + D("1e-44")
                    for a, b in zip(roots[small], roots[big])))
    return roots, independent


def difference(a, b):
    return a - b if a is not None and b is not None else None


def first(values):
    return values[0] if len(values) else None


def anchor(n, point, g, h, levels):
    require(set(point) == {"n", "moments", "roots", "ranks", "offsets"})
    require(type(point["n"]) is int and point["n"] == n)
    moments = {key: list(map(rational, vals))
               for key, vals in point["moments"].items()}
    require(set(moments) == {"vac", "J", "T"})
    d, u = len(g)//2, 2*n-1
    require(moments["vac"] == [
        g[0, 0], g[0, d]/u, g[d, d]/u**2, g[d, d]/u**2,
        (h[d, d] - u*g[d, d])/u**3])
    require(moments["T"] == [g[d-1, d-1], g[d-1, 2*d-1]/u])
    require(moments["J"][0] == g[0, 0]*F(n*n*(n-1), 15))

    expected, ranks = {}, {}
    for key in ("vac", "J", "T"):
        m = moments[key]
        require(len(m) == (2 if key == "T" else 5))
        a, b = m[:2]
        require(a > 0 and a+b >= 0)
        expected[key+"1"] = [dec(u*(1 + b/a))]
        ranks[key+"1"] = 1
        if key == "T":
            continue
        c, k, e = m[2:]
        det = a*c - b*b
        require(c == k and c >= 0 and det >= 0)
        require(c+e >= 0 and (a+b)*(c+e) >= (b+c)**2)
        if det == 0:
            require(a*e == b*c)
        rank = (0 if c == 0 else
                1 if (10**9+1)**2*b*b >= (10**9-1)**2*a*c else 2)
        ranks[key+"2"] = rank
        pair = []
        if rank == 2:
            # det(C - x G) = det(G)x² - (ae-bc)x + be-c².
            trace = a*e - b*c
            disc = trace*trace - 4*det*(b*e - c*c)
            require(disc > 0)
            center = dec(u*(1 + trace/(2*det)))
            radius = dec(u*u*disc/(4*det*det)).sqrt()
            pair = [center-radius, center+radius]
        expected[key+"2"] = pair

    same(point["ranks"], ranks)
    require(set(point["roots"]) == set(expected))
    actual = {}
    for key, target in expected.items():
        values = [decimal(x) for x in point["roots"][key]]
        require(len(values) == len(target) and values == sorted(values))
        for x, y in zip(values, target):
            close_decimal(x, y)
        actual[key] = values

    for channel, name in (("vac1", "one"), ("vac2", "pair"), ("T1", "stress1")):
        if actual[channel]:
            require(len(actual[channel]) == len(levels[name]))
            for x, y in zip(actual[channel], levels[name]):
                close_decimal(x, y, D("1e-43"))

    offsets = {"S2": (expected["vac2"][1] - expected["vac2"][0]
                      if expected["vac2"] else None)}
    for key in ("J1", "J2", "T1"):
        offsets[key] = difference(first(expected[key]),
                                  first(expected["vac" + key[-1]]))
    require(set(point["offsets"]) == set(offsets))
    for key, value in offsets.items():
        raw = point["offsets"][key]
        close_decimal(None if raw is None else decimal(raw), value)
    return actual, expected


def normalize(s, gap, factor):
    if s is None:
        return None, "MISSING_S"
    if gap is None:
        return None, "MISSING_SCALE"
    if gap <= 0:
        return None, "NONPOSITIVE_SCALE"
    return factor*s/gap, "CONDITIONAL"


def ratio(t, j):
    return 2*t/(3*j) if t is not None and j is not None and min(t, j) > 0 else None


def text(x):
    return None if x is None else str(x)


def calibration(n, levels, ref):
    # Preserve the published precision and rounding for byte-level comparisons.
    with localcontext(Context(prec=70)):
        v1, v2 = first(ref["vac1"]), first(ref["vac2"])
        j1, j2 = first(ref["J1"]), first(ref["J2"])
        t1 = first(levels["stress1"])
        t2 = first(levels["stress2"]) if len(levels["stress2"]) == 2 else None
        common = dict(J1=difference(j1, v1), J2=difference(j2, v2),
                      T1=difference(t1, v1), T2=difference(t2, v2))
        scales = {f"T{i}_over_J{i}": text(ratio(common["T"+i], common["J"+i]))
                  for i in ("1", "2")}
        spaces = {}
        for name in SPACES:
            roots = levels[name]
            vacuum = roots[0]
            s = roots[1] - vacuum if len(roots) > 1 else None
            require(s is None or s > 0)
            gaps = dict(common, Jblock=difference(j2, vacuum),
                        Tblock=difference(t2, vacuum))
            dims, flags = {}, {}
            for key in MARKS:
                value, flag = normalize(s, gaps[key], 2 if key[0] == "J" else 3)
                dims[key], flags[key] = text(value), flag
            spaces[name] = dict(vacuum=str(vacuum), s=text(s),
                                gaps={k: text(v) for k, v in gaps.items()},
                                dimensions=dims, flags=flags)
        return dict(n=n, spaces=spaces, scales=scales)


def verify_independent_gaps(report, eigen, ref):
    # Float roots independently check energy differences. Certified Decimal
    # differences determine signs and eligibility close to zero.
    def compare(value, target):
        if target is None:
            require(value is None)
        else:
            near(decimal(value), target)

    j1, j2 = (first(ref[k]) for k in ("J1", "J2"))
    v1, v2 = (first(ref[k]) for k in ("vac1", "vac2"))
    t1 = eigen["stress1"][0]
    t2 = eigen["stress2"][0] if len(eigen["stress2"]) == 2 else None
    for name in SPACES:
        item = report["spaces"][name]
        e = eigen[name]
        compare(item["vacuum"], e[0])
        compare(item["s"], e[1]-e[0] if len(e) > 1 else None)
        targets = {
            "J1": difference(j1, v1), "J2": difference(j2, v2),
            "T1": t1-float(v1),
            "T2": t2-float(v2) if t2 is not None and v2 is not None else None,
            "Jblock": float(j2)-e[0] if j2 is not None else None,
            "Tblock": t2-e[0] if t2 is not None else None,
        }
        for key, target in targets.items():
            compare(item["gaps"][key], target)


def csv_bytes(rows):
    stream = io.StringIO(newline="")
    csv.writer(stream, lineterminator="\n").writerows(rows)
    return stream.getvalue().encode("utf-8-sig")


def anchor_csv(points):
    rows = [("N,S2,J2,T1,J1,DeltaS_J2,DeltaS_T1,DeltaS_J1,"
             "scale_T1_over_J2,scale_T1_over_J1,status_J2,status_T1,"
             "status_J1").split(",")]
    with localcontext(Context(prec=80)):
        for p in points:
            s, j, t, k = (None if p["offsets"][key] is None
                          else decimal(p["offsets"][key])
                          for key in ("S2", "J2", "T1", "J1"))
            dims, flags = zip(normalize(s, j, 2), normalize(s, t, 3),
                              normalize(s, k, 2))
            rows.append([p["n"], s, j, t, k, *dims, ratio(t, j), ratio(t, k),
                         *flags])
    return csv_bytes(rows)


def estimates(reports):
    rows = [["N", "space", "vacuum", "s", *MARKS,
             *("DeltaS_" + x for x in MARKS),
             *("status_" + x for x in MARKS),
             *("scale_" + x for x in RATIOS)]]
    for report in reports:
        for name in SPACES:
            p = report["spaces"][name]
            rows.append([report["n"], name, p["vacuum"], p["s"],
                         *(p[group][k] for group in ("gaps", "dimensions", "flags")
                           for k in MARKS),
                         *(report["scales"][k] for k in RATIOS)])
    require(all(len(row) == 24 for row in rows))
    return csv_bytes(rows)


def reconstruct(contents, proofs, portable):
    reports = []
    for stage, _, sizes, jobs in WAVES:
        proof = proofs[stage]
        poles, anchors = {}, {}
        for label, ns in jobs.items():
            raw = contents[f"raw/{label}.json"]
            require(sha(raw) == proof["jobs"][label]["sha256"])
            obj = parse(raw)
            kind = "anchor" if label.endswith("a") else "pole"
            require(obj["schema"] == "so3-block/2" and obj["label"] == label)
            same(obj["case"], dict(kind=kind, sizes=ns))
            if kind == "anchor":
                require(set(obj) == {"schema", "case", "label", "document",
                                     "standalone_sha256"})
                doc = obj["document"]
                rows = doc["points"]
                same({k: v for k, v in doc.items() if k != "points"},
                     dict(schema="so3-ritz/1", version="1.0.0", scalar_only=False,
                          rank_cut="1/1000000000",
                          model=dict(g=1, V0=1, filling="half", orbitals=ns)))
                require(sha(anchor_csv(rows)) == obj["standalone_sha256"])
                target = anchors
            else:
                require(set(obj) == {"schema", "case", "label", "rows"})
                rows, target = obj["rows"], poles
            require(len(rows) == len(ns))
            for n, row in zip(ns, rows):
                require(n not in target)
                require((row["n"] if kind == "anchor" else row["matrix"]["n"]) == n)
                target[n] = row

        require(sorted(poles) == sorted(anchors) == sizes)
        batch = []
        for n in sizes:
            g, h = matrices(poles[n], n)
            levels, eigen = spectrum(n, g, h, poles[n]["levels"])
            ref, independent_ref = anchor(n, anchors[n], g, h, levels)
            report = calibration(n, levels, ref)
            verify_independent_gaps(report, eigen, independent_ref)
            batch.append(report)

        require(sha(canonical(batch)) == proof["calibration"])
        if stage == "bs_check4":
            matrices_only = [{k: v for k, v in poles[n]["matrix"].items()
                              if k != "n"} for n in sizes]
            shared = dict(calibration=sha(canonical(batch)),
                          matrices=sha(canonical(matrices_only)),
                          csv=sha(estimates(batch)))
            for hashes in portable:
                for key, digest in shared.items():
                    require(hashes[key] == digest)
            require(sha(canonical([poles[n] for n in sizes])) ==
                    portable[1]["pole_rows"])
            require(sha(canonical([anchors[n] for n in sizes])) ==
                    portable[1]["anchor_points"])
        reports.extend(batch)

    require([r["n"] for r in reports] == list(range(2, 13)))
    require(contents["calibrations.json"] == pretty(reports))
    require(contents["estimates.csv"] == estimates(reports))
    exported = list(csv.reader(io.StringIO(
        contents["estimates.csv"].decode("utf-8-sig")), strict=True))
    require(len(exported) == 56 and all(len(row) == 24 for row in exported))
    return reports


def markdown(raw, reports):
    def fmt(x):
        return "—" if x is None else format(float(x), ".6g")

    def table(header, rows):
        def line(row):
            return "| " + " | ".join(map(str, row)) + " |"
        return "\n".join(map(line, [header, ["---:"]*len(header), *rows]))

    main, extra = [], []
    for r in reports:
        m = r["spaces"]
        p = m["shared2"]
        d, g = p["dimensions"], p["gaps"]
        main.append([r["n"], *map(fmt, (
            d["J2"], d["T2"], r["scales"]["T2_over_J2"],
            m["pair"]["dimensions"]["J2"], m["all2"]["dimensions"]["J2"],
            p["s"], g["J2"], g["T2"]))])
        extra.append([r["n"], *map(fmt, (
            d["Jblock"], d["Tblock"], d["J1"], d["T1"],
            m["shared1"]["dimensions"]["J2"], m["all1"]["dimensions"]["J2"]))])

    body = raw.decode("utf-8")
    require(body.endswith("\n") and "\r" not in body)
    parts = body[:-1].split("\n\n")
    require(len(parts) == 12)
    require(parts[0] == "# S 的有限尺寸标度维数估计")
    require(parts[6] == "## 真空和投影深度的敏感性")
    require(parts[9] == "## 证据边界")
    require(parts[4] == table(
        ["N", "Δ̂S(J₂)", "Δ̂S(T₂)", "ρ", "pair(J₂)", "all2(J₂)", "s", "j₂", "t₂"],
        main))
    require(parts[8] == table(
        ["N", "Δ̂S(Jb)", "Δ̂S(Tb)", "Δ̂S(J₁)", "Δ̂S(T₁)", "shared1(J₂)", "all1(J₂)"],
        extra))
    require(all("|" not in p for i, p in enumerate(parts) if i not in (4, 8)))
    require("SO(3) Block Ritz 2.0.0" in parts[1] and "shared2" in parts[2])
    require("2s/j₂" in parts[3] and "3s/t₂" in parts[3])
    require("estimates.csv" in parts[5] and "sources.json" in parts[11])


def plot_data(raw, reports):
    panels = parse(raw)
    require(raw == pretty(panels) and len(panels) == 4)
    specs = [
        ("Scaling dimension by reference",
         [(r"$2s/j_2$", "shared2", "J2"), (r"$3s/t_2$", "shared2", "T2")]),
        ("Energy units from stress and current",
         [("Depth 2", None, RATIOS[0]), ("Depth 1", None, RATIOS[1])]),
        ("Scalar trial spaces at fixed current scale",
         [(x, x, "J2") for x in ("shared2", "pair", "all2")]),
        ("Sensitivity to the reference vacuum",
         [("J, pair vacuum", "shared2", "J2"),
          ("J, block vacuum", "shared2", "Jblock"),
          ("T, block vacuum", "shared2", "Tblock")]),
    ]
    for panel, (title, specs_for_panel) in zip(panels, specs):
        require(set(panel) == {"title", "series", "bounds", "xlim", "ylim"})
        require(panel["title"] == title)
        require(len(panel["series"]) == len(specs_for_panel))
        bounds, xl, yl = panel["bounds"], panel["xlim"], panel["ylim"]
        require(len(bounds) == 4 and len(xl) == len(yl) == 2)
        require(all(type(x) in (float, int) and math.isfinite(x)
                    for x in bounds + xl + yl))
        require(0 < bounds[0] < bounds[2] < 1 and 0 < bounds[1] < bounds[3] < 1)
        near(xl, [1.45, 12.55], 1e-12)
        require(yl[0] < yl[1])
        for series, (label, space, key) in zip(panel["series"], specs_for_panel):
            points, missing = [], []
            for report in reports:
                n = report["n"]
                value = (report["scales"][key] if space is None
                         else report["spaces"][space]["dimensions"][key])
                if value is None:
                    missing.append(n)
                else:
                    y = float(value)
                    require(math.isfinite(y) and xl[0] < n < xl[1]
                            and yl[0] < y < yl[1])
                    points.append([n, y])
            same(series, dict(series=label, points=points, missing=missing))
    a, b, c, d = [p["bounds"] for p in panels]
    require(a[2] < b[0] and c[2] < d[0] and c[3] < a[1] and d[3] < b[1])


def figures(png, pdf):
    require(png.startswith(b"\x89PNG\r\n\x1a\n"))
    require(png.endswith(b"\x00\x00\x00\x00IEND\xaeB`\x82"))
    with Image.open(io.BytesIO(png), formats=["PNG"]) as im:
        require(im.format == "PNG" and im.size == (2480, 1760))
        im.verify()
    with Image.open(io.BytesIO(png), formats=["PNG"]) as im:
        im.load()
        require(any(lo != hi for lo, hi in im.convert("RGB").getextrema()))

    require(pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF"))
    require(len(re.findall(rb"/Type\s*/Page\b", pdf)) == 1)
    require(b"/MediaBox" in pdf and b"/Contents" in pdf and b"endstream" in pdf)
    trailer = re.search(rb"startxref\s+([0-9]+)\s+%%EOF\s*\Z", pdf)
    require(trailer is not None)
    offset = int(trailer.group(1))
    require(0 < offset < len(pdf) and pdf[offset:].startswith(b"xref"))


def main():
    require(sys.flags.isolated and sys.dont_write_bytecode)
    require(len(sys.argv) == 2 and re.fullmatch(r"block[1-9][0-9]*", sys.argv[1]))
    sources, proofs, portable = evidence()
    contents = publication(sys.argv[1], sources, proofs)
    with localcontext(Context(prec=110)):
        reports = reconstruct(contents, proofs, portable)
    markdown(contents["block.md"], reports)
    plot_data(contents["block-points.json"], reports)
    figures(contents["block.png"], contents["block.pdf"])
    return len(contents), len(reports), sum(len(r["spaces"]) for r in reports)


if __name__ == "__main__":
    try:
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()), \
                warnings.catch_warnings():
            warnings.simplefilter("error")
            for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                             "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
                os.environ[variable] = "1"
            import numpy as np
            from PIL import Image

            np.seterr(divide="raise", invalid="raise", over="raise")
            file_count, size_count, row_count = main()
    except BaseException as exc:
        frame = exc.__traceback__
        line = 0
        while frame is not None:
            if (frame.tb_frame.f_globals is globals()
                    and frame.tb_frame.f_code.co_name not in
                    {"require", "same", "near", "tiny", "close_decimal"}):
                line = frame.tb_lineno
            frame = frame.tb_next
        print(type(exc).__name__, line)
        sys.exit(1)
    print(f"VERIFIED files={file_count} sizes={size_count} rows={row_count}")
