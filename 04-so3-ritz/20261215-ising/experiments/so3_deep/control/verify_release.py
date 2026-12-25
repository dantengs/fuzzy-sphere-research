"""Independent SO(3) publication postcheck. Run with python -I -B.
Read-only. Authenticates published summaries against local approvals and pins.
No solver, external access, project imports, vector reconstruction or rendering.
Unpublished residuals and sensitivity decisions remain authenticated evidence.
The checker cannot independently authenticate the cluster or prove completeness
of either eigensolve. Plot coordinates are checked, not rendered pixels.
Authored blind, without inspecting publications or executing this checker.
"""
import sys
import csv
import io
import json
import math
import re
import stat
import zipfile
import warnings
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

E = "experiments/so3_deep/"
C = E + "control/"
K = ("S", "J", "T")
ERR = ("H", "L2", "C2", "PH")
D = (1, 2, 4, 8, 12, 16, 24, 32, 48, 64)
NS = tuple(range(3, 8))
LABELS = {"S": (0, 0, 1), "J": (2, 3, -1),
          "T": (6, 0, 1), "L1": (2, 0, -1)}
CHECKS = ("basis clusters connected dipole full_residual labels nested neutral "
          "quadrupoles ratio replay replica termination").split()
TOL, STABLE = 1e-7, 1e-8
HEX = re.compile(r"[0-9a-f]{64}")
COUNTS = {}


def require(ok):
    if not ok:
        raise AssertionError


def count(key):
    COUNTS[key] = COUNTS.get(key, 0) + 1


def digest(b):
    return sha256(b).hexdigest()


def canonical(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode("ascii")


def equal(x, y):
    require(canonical(x) == canonical(y))


def number(x):
    require(type(x) in (int, float) and math.isfinite(x))
    return x


def near(x, y, tol=1e-9):
    require(abs(number(x) - number(y)) <= tol * max(1., abs(y)))


def optional(x, y, tol=1e-9):
    if x is None or y is None:
        require(x is y)
    else:
        near(x, y, tol)


def unique(pairs):
    d = dict(pairs)
    require(len(pairs) == len(d))
    return d


def invalid(_):
    raise ValueError


def decode(b):
    return json.loads(b, object_pairs_hook=unique, parse_constant=invalid,
                      parse_float=lambda s: number(float(s)))


def read(name):
    parts = name.split("/")
    require(all(re.fullmatch(r"[A-Za-z0-9_.-]+", p)
                and p not in (".", "..") for p in parts))
    p = Path.cwd()
    for i, part in enumerate(parts):
        p = p / part
        s = p.lstat()
        require(not stat.S_ISLNK(s.st_mode))
        require(not getattr(s, "st_file_attributes", 0) & 0x400)
        require((stat.S_ISREG if i == len(parts)-1 else stat.S_ISDIR)(s.st_mode))
    return p.read_bytes()


def approval(home, stage, source):
    require(re.fullmatch(r"[bc][sml]_check[1-9][0-9]*", stage))
    proof = read(home + "proofs/" + stage + ".json")
    note = read(home + "reviews/" + stage + ".md")
    gate = decode(read(home + "reviews/" + stage + ".json"))
    p = decode(proof)
    require(p["stage"] == gate["stage"] == stage)
    require(p["verified"] is True and gate["cleared"] is True)
    require(gate["proof"] == digest(proof))
    require(gate["review_sha256"] == digest(note))
    require(set(p["records"]) == {source, stage})
    require(HEX.fullmatch(p["calibration"]))
    for mapping in (p["sources"], p["records"]):
        require(mapping and all(HEX.fullmatch(v) for v in mapping.values()))
    for job in p["jobs"].values():
        require(all(HEX.fullmatch(job[k]) for k in ("sha256", "receipt", "runtime")))
        require(0 < number(job["peak_kib"]) <= 12*1024**2)
        require(0 <= number(job["cpu_seconds"]) < 3800)
    return p


def approvals():
    control = decode(read(C + "plan.json"))
    block = decode(read(E + "plan.json"))
    require(control["schema"] == "so3-control-plan/1")
    require(block["schema"] == "so3-block-plan/2")
    stages = control["stages"]
    names = [s for s, v in stages.items() if "source" in v]
    require(len(names) == 3)
    cg, bg = [], []
    for i, (prefix, ns) in enumerate(zip(("cs", "cm", "cl"), ([3, 4], [5, 6], [7]))):
        stage = names[i]
        require(re.fullmatch(prefix + r"_check[1-9][0-9]*", stage))
        spec = stages[stage]
        source = spec["source"]
        require(source == stage.replace("_check", ""))
        primary = stages[source]
        require(primary.get("gate") == (names[i-1] if i else None))
        key, = spec["jobs"]
        require(key == prefix + "verify")
        job = spec["jobs"][key]
        case = job["cases"]
        require(job["entry"] == "control_audit")
        equal(case["sizes"], ns)
        equal(case["checks"], CHECKS)
        expected = {}
        for n in ns:
            expected[prefix+"t"+str(n)] = dict(n=n, kind="trial")
            expected[prefix+"r"+str(n)] = dict(n=n, kind="reference", seed=2026121400+n)
        equal(case["inputs"], expected)
        equal(case["second_seeds"], {str(n): 2026121500+n for n in ns})
        require(set(primary["jobs"]) == set(expected) == set(job["inputs"]))
        require(len(job["inputs"]) == len(expected))
        for name, inp in primary["jobs"].items():
            require(inp["entry"] == "control_worker")
            equal(inp["cases"], expected[name])
        p = approval(C, stage, source)
        require(set(p["jobs"]) == set(expected) | {key})
        for name in ("plan.json", "plan.md", "campaign.py", "proof.py",
                     "control_audit.py", "control_worker.py", "control_replay.py"):
            require(p["sources"][C+name] == digest(read(C+name)))
        for name in ("neutral.py", "independent.py", "ladder.py", "assess.py"):
            require(HEX.fullmatch(p["sources"]["so3_deep/validation/"+name]))
        if cg:
            equal(p["sources"], cg[0][3]["sources"])
        cg.append((stage, ns, key, p, expected))

    for stage, ns in (("bs_check4", list(range(2, 6))),
                      ("bm_check1", list(range(6, 9))),
                      ("bl_check1", list(range(9, 13)))):
        spec = block["stages"][stage]
        source = spec["source"]
        jobs = block["stages"][source]["jobs"]
        raw = {k: v["cases"] for k, v in jobs.items()
               if v["cases"]["kind"] in ("pole", "anchor")}
        require(all(re.fullmatch(r"b[sml](?:a|p[0-9]*)", k) for k in raw))
        p = approval(E, stage, source)
        require(set(p["jobs"]) == set(jobs) | set(spec["jobs"]))
        for name in ("plan.json", "plan.md", "campaign.py", "proof.py"):
            require(p["sources"][E+name] == digest(read(E+name)))
        bg.append((stage, ns, sorted(raw), p, raw))

    q = decode(read(C + "proofs/quadrupoles.json"))
    require(q["unchanged"] is True and set(q["matched"]) == set(cg[0][4]))
    require(len(q["manifests"]) == 2 and all(HEX.fullmatch(v) for v in q["manifests"]))
    for name, row in q["matched"].items():
        require(set(row) == {"original", "current", "vectors", "unaffected"})
        require(all(HEX.fullmatch(v) for v in row.values()))
        require(row["original"] == row["unaffected"])
        require(row["current"] == cg[0][3]["jobs"][name]["sha256"])
    return bg, cg


def publication(ticket, groups, block_ticket):
    control = ticket.startswith("control")
    home = C if control else E
    folder = ("scratch/so3_control/" if control else "scratch/so3_deep/") + ticket + "/"
    title = "Control-results.zip" if control else "Block-results.zip"
    rec = decode(read(home + ticket + ".json"))
    require(set(rec) == {"schema", "ticket", "archive", "sha256", "sources", "count"})
    require(rec["schema"] == "so3-publication-receipt/2")
    require(rec["ticket"] == ticket and rec["archive"] == title)
    archive = read(folder + title)
    require(digest(archive) == rec["sha256"])
    files = {}
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        manifest = z.read("sources.json")
        require(digest(manifest) == rec["sources"])
        meta = decode(manifest)
        require(set(meta) == {"schema", "sources", "groups", "files"})
        require(meta["schema"] == "so3-publication/2")
        keys = set(meta["files"])
        expected = ({"control.md", "control.pdf", "control.png", "control-points.json",
                     "plan.md", "dimensions.csv", "depths.csv", "diagnostics.csv",
                     "cross-space.csv", "quadrupoles.csv"} if control else
                    {"block.md", "block.pdf", "block.png", "block-points.json",
                     "estimates.csv", "calibrations.json"})
        tower = control and "tower.csv" in keys
        if tower:
            expected.update(("tower.csv", "tower.md"))
        for _, _, raw, _, _ in groups:
            for name in ([raw] if control else raw):
                expected.add("raw/" + name + ".json")
        require(keys == expected)
        require(z.namelist() == sorted(expected | {"sources.json"}))
        require(rec["count"] == len(expected)+1)
        require(read(folder+"sources.json") == manifest)
        for entry in z.infolist():
            require(entry.orig_filename == entry.filename and not entry.is_dir())
            require(entry.compress_type == zipfile.ZIP_DEFLATED)
            require(entry.external_attr >> 16 == 0o100644)
            require(not entry.flag_bits & 1)
        for name in sorted(expected):
            data = z.read(name)
            require(digest(data) == meta["files"][name])
            require(data == read(folder+name))
            files[name] = data
    equal(meta["groups"], [dict(stage=s, sizes=ns, raw=k, calibration=p["calibration"])
                           for s, ns, k, p, _ in groups])
    pins = meta["sources"]
    require(all(HEX.fullmatch(v) for v in pins.values()))
    common = {home + x for x in ("campaign.py", "proof.py", "plan.json", "plan.md")}
    common.update((E+"artifacts.py", E+"publication.md"))
    for stage, _, _, _, _ in groups:
        common.update(home + sub + stage + ext for sub, ext in
                      (("proofs/", ".json"), ("reviews/", ".json"), ("reviews/", ".md")))
    if control:
        common.update(C+x for x in ("publish_control.py", "repeat_control.py",
                                     "proofs/quadrupoles.json", "failures/cs_check6.json"))
        common.update(C+x for x in ("records/cs6.json", "records/cs9.json", "check_order.py"))
        for stage, ns, _, _, _ in groups:
            supplement = C+"proofs/ordered_"+stage+".json"
            common.add(supplement)
            sources = {C+"proofs/"+stage+".json", C+"check_order.py"}
            if stage=="cs_check9":
                sources.update(C+x for x in ("records/cs6.json", "records/cs9.json", "repeat_control.py",
                             "proofs/quadrupoles.json", "failures/cs_check6.json"))
            equal(decode(read(supplement)),dict(stage=stage,ordered_replay=True,sizes=ns,
                  sources={k:digest(read(k)) for k in sorted(sources)}))
        common.add(E+block_ticket+".json")
        if tower or C+"tower.py" in pins:
            common.update((C+"tower.py", C+"tower.md"))
        require(set(pins) == common)
        require(files["plan.md"] == read(C+"plan.md"))
        if tower:
            require(files["tower.md"] == read(C+"tower.md"))
        if b'files["tower.csv"]' in read(C+"publish_control.py"):
            require(tower)
    else:
        common.update((E+"publish_block.py", E+"proofs/repeat.json"))
        # Historical and external-package pins are checked as identifiers only.
        other = {E+x for x in ("portable1.json", "portable1_job.json", "portable2.json",
                 "portable2_job.json", "portable_check2.py", "portable2.sh", "release2.json",
                 "portable.sh", "portable_check.py", "repeat.py", "failures/bs_check3.json",
                 "failures/bs_check3_review.md", "records/bs3.json")}
        other.update(("so3_deep/run.py", "so3_deep/calibrate.py"))
        require(set(pins) == common | other)
        for _, _, _, proof, _ in groups:
            require(pins["so3_deep/calibrate.py"] == proof["sources"]["so3_deep/calibrate.py"])
    for name in sorted(common):
        require(digest(read(name)) == pins[name])
    for _, _, raw, p, _ in groups:
        for key in ([raw] if control else raw):
            require(digest(files["raw/"+key+".json"]) == p["jobs"][key]["sha256"])
    count("archives")
    return files


def roots(values):
    x = [float(v) for v in values]
    require(all(math.isfinite(v) for v in x) and x == sorted(x))
    return x


def block_material(files, groups):
    cal = decode(files["calibrations.json"])
    require([x["n"] for x in cal] == list(range(2, 13)))
    material = {}
    for stage, ns, names, proof, cases in groups:
        selected = [cal[n-2] for n in ns]
        require(digest(canonical(selected)) == proof["calibration"])
        for key in names:
            doc = decode(files["raw/"+key+".json"])
            require(doc["schema"] == "so3-block/2" and doc["label"] == key)
            equal(doc["case"], cases[key])
            kind = doc["case"]["kind"]
            rows = doc["rows"] if kind == "pole" else doc["document"]["points"]
            require(len(rows) == len(cases[key]["sizes"]))
            for n, row in zip(cases[key]["sizes"], rows):
                require(n in ns and (row["matrix"]["n"] if kind == "pole" else row["n"]) == n)
                item = material.setdefault(n, {})
                require(kind not in item)
                item[kind] = row
    require(sorted(material) == list(range(2, 13)))
    require(all(set(v) == {"pole", "anchor"} for v in material.values()))

    sheet = list(csv.reader(io.StringIO(files["estimates.csv"].decode("utf-8-sig"))))
    marks = sheet[0][4:10]
    require(set(marks) == {"J1", "T1", "J2", "T2", "Jblock", "Tblock"})
    require(sheet[0] == ["N", "space", "vacuum", "s", *marks,
             *["DeltaS_"+k for k in marks], *["status_"+k for k in marks],
             "scale_T2_over_J2", "scale_T1_over_J1"])
    require(len(sheet) == 56 and all(len(r) == 24 for r in sheet))
    lookup = unique([((int(r[0]), r[1]), r) for r in sheet[1:]])
    require(set(lookup) == {(n, k) for n in range(2, 13)
                           for k in ("pair", "shared1", "shared2", "all1", "all2")})
    for n in NS:
        item = material[n]
        levels, anchor = item["pole"]["levels"], item["anchor"]
        ar, ranks = anchor["roots"], anchor["ranks"]
        require(set(ar) == set(ranks) == {"vac1", "vac2", "J1", "J2", "T1"})
        require(set(anchor["offsets"]) == {"S2", "J1", "J2", "T1"})
        for tag in ("vac", "J"):
            a, b, c, k, _ = map(Fraction, anchor["moments"][tag])
            require(a > 0 and c == k and c >= 0 and a*c >= b*b)
            rank = 0 if not c else 1 if (10**9+1)**2*b*b >= (10**9-1)**2*a*c else 2
            require(ranks[tag+"1"] == 1 and ranks[tag+"2"] == rank)
            require(len(roots(ar[tag+"1"])) == 1)
            require(len(roots(ar[tag+"2"])) == (2 if rank == 2 else 0))
        require(ranks["T1"] == len(roots(ar["T1"])) == 1)
        sroots = roots(levels["shared2"]["roots"])
        troots = roots(levels["stress2"]["roots"])
        require(len(sroots) == levels["shared2"]["rank"] == 2*((n+1)//2)-2)
        require(len(troots) == levels["stress2"]["rank"] == (1 if n < 4 else 2))
        near(float(ar["vac1"][0]), float(levels["one"]["roots"][0]), 2e-10)
        near(float(ar["T1"][0]), float(levels["stress1"]["roots"][0]), 2e-10)
        if ar["vac2"]:
            for x, y in zip(roots(ar["vac2"]), roots(levels["pair"]["roots"])):
                near(x, y, 2e-10)

        def first(k):
            return float(ar[k][0]) if ar[k] else None

        def gap(x, y):
            return x-y if x is not None and y is not None else None

        v, s = sroots[0], sroots[1]-sroots[0]
        t2 = troots[0] if len(troots) == 2 else None
        gaps = dict(J1=gap(first("J1"), first("vac1")),
                    T1=gap(first("T1"), first("vac1")),
                    J2=gap(first("J2"), first("vac2")),
                    T2=gap(t2, first("vac2")),
                    Jblock=gap(first("J2"), v), Tblock=gap(t2, v))
        report = cal[n-2]
        r = report["spaces"]["shared2"]
        near(float(r["vacuum"]), v, 2e-10)
        near(float(r["s"]), s, 2e-10)
        for key, g in gaps.items():
            stored = r["gaps"][key]
            optional(float(stored) if stored is not None else None, g, 2e-10)
            status = ("MISSING_SCALE" if g is None else
                      "NONPOSITIVE_SCALE" if g <= 0 else "CONDITIONAL")
            require(r["flags"][key] == status)
            x = r["dimensions"][key]
            if status == "CONDITIONAL":
                near(float(x), s*(2 if key.startswith("J") else 3)/g, 2e-10)
                with localcontext() as ctx:
                    ctx.prec = 80
                    u = Decimal(r["s"])*(2 if key.startswith("J") else 3)/Decimal(stored)
                    require(abs(Decimal(x)-u) < Decimal("1e-65")*max(1, abs(u)))
            else:
                require(x is None)
        for tag in ("2", "1"):
            j, t = gaps["J"+tag], gaps["T"+tag]
            x = report["scales"]["T"+tag+"_over_J"+tag]
            y = (t/3)/(j/2) if None not in (j, t) and min(j, t) > 0 else None
            optional(float(x) if x is not None else None, y, 2e-10)
        expected = [str(n), "shared2", r["vacuum"], r["s"],
                    *[r["gaps"][k] for k in marks],
                    *[r["dimensions"][k] for k in marks],
                    *[r["flags"][k] for k in marks],
                    *[report["scales"]["T"+k+"_over_J"+k] for k in ("2", "1")]]
        require(lookup[n, "shared2"] == ["" if x is None else str(x) for x in expected])
        # A deflated J2 may use J1 only for the effective-root intersection.
        item["targets"] = {"S": sroots, "J": roots(ar["J2"] or ar["J1"]), "T": troots}
    return material


def audit_rows(files, groups):
    rows = []
    for stage, ns, key, proof, inputs in groups:
        doc = decode(files["raw/"+key+".json"])
        require(set(doc) == {"schema", "verified", "inputs", "sizes",
                             "checks", "calibration", "assessments"})
        require(doc["schema"] == "so3-control-audit/1" and doc["verified"] is True)
        equal(doc["checks"], CHECKS)
        equal(doc["sizes"], ns)
        equal(doc["inputs"], {k: proof["jobs"][k]["sha256"] for k in inputs})
        group = doc["assessments"]
        require([r["n"] for r in group] == ns)
        require(digest(canonical(group)) == doc["calibration"] == proof["calibration"])
        rows.extend(group)
        count("audits")
    require(tuple(r["n"] for r in rows) == NS)
    return rows


def probe(p, length):
    require(set(p) == {"norm", "weights"})
    norm, w = number(p["norm"]), p["weights"]
    require(norm >= 0 and (w is not None) == (norm > 1e-12))
    if w is not None:
        require(len(w) == length and all(number(v) >= 0 for v in w))
        require(math.fsum(w) <= 1.00000011)


def reference(a):
    ref, d = a["reference"], a["basis"]
    modes, prior, rep = ref["modes"], a["pre_rotation"], a["replica"]
    require(type(d) is int and d > 0)
    require((d <= 1024) == (a["n"] <= 4))
    require(len(modes) == len(prior) == len(rep) == (d if d <= 1024 else 48))
    for values in (prior, rep):
        require(all(number(v) >= -1e-9 for v in values) and values == sorted(values))
    ids = [0]
    for x, y in zip(prior, prior[1:]):
        ids.append(ids[-1] + int(y-x > STABLE))
    clusters = {}
    for i, m in enumerate(modes):
        require(m["cluster"] == ids[i])
        require(m["cut"] is (ids[i] == ids[-1] and len(modes) < d))
        require(set(m["errors"]) == set(ERR) and set(m["labels"]) == set(ERR[1:]))
        require(all(number(v) >= 0 for v in m["errors"].values()))
        require(all(math.isfinite(number(v)) for v in m["labels"].values()))
        require(number(m["E"]) >= -1e-9)
        if i:
            require(m["E"] >= modes[i-1]["E"]-TOL)
        clusters.setdefault(ids[i], []).append(i)
    for ix in clusters.values():
        e = [modes[i]["E"] for i in ix]
        require(max(e)-min(e) <= len(ix)*1.01e-8)
        lo, hi = prior[ix[0]], prior[ix[-1]]
        require(min(e) >= lo-1e-9*max(1., abs(lo)))
        require(max(e) <= hi+1e-9*max(1., abs(hi)))
    indices = {}
    for k, targets in LABELS.items():
        indices[k] = [i for i, m in enumerate(modes)
                      if not m["cut"] and max(m["errors"].values()) < TOL
                      and all(abs(m["labels"][z]-v) < TOL
                              for z, v in zip(ERR[1:], targets))]
    equal(ref["indices"], indices)
    expected = set()
    if indices["S"]:
        expected.update(("S", "J", "T", "Tpair", "Tdensity", "vacuum_dipole"))
        if len(indices["S"]) >= 2:
            expected.add("scalar_dipole")
    require(set(ref["probes"]) == expected)
    for p in ref["probes"].values():
        probe(p, len(modes))
    return modes, indices


def coverage(a, edge):
    m = [q["E"] for q in a["reference"]["modes"] if q["E"] <= edge]
    r = [v for v in a["replica"] if v <= edge]
    good = (len(m) == len(r) and all(abs(x-y) < TOL for x, y in zip(m, r))
            and (len(r) < len(a["replica"]) or len(r) == a["basis"]))
    ordered = [v for v in a["pre_rotation"] if v <= edge]
    require(len(ordered)==len(m) and ordered==sorted(ordered) and r==sorted(r))
    for comparison in (ordered, sorted(m)):
        test = (len(comparison)==len(r) and (len(r)<len(a["replica"]) or len(r)==a["basis"])
                and all(abs(x-y)<TOL for x,y in zip(comparison,r)))
        require(test == good)
    return [len(m), len(r)], good


def replay(a, tag):
    history = a["trial_paths"][tag]
    info, replayed = a["termination"][tag], a["replay"][tag]
    n = a["n"]
    width = max(1, (n+1)//2-1) if tag == "S" else 1
    seed_width = width
    blocks, size = [], 0
    for i, pivot in enumerate(info["pivots"], 1):
        size += width
        require(width > 0 and size < a["basis"] and pivot["depth"] == i < 64)
        blocks.append(size)
        z = pivot["singular"]
        require(len(z) == len(pivot["relative"]) == width)
        require(z == sorted(z, reverse=True) and all(number(v) >= 0 for v in z))
        scale = number(pivot["scale"])
        require(scale >= 1)
        for v, w in zip(z, pivot["relative"]):
            require(abs(v/scale-number(w)) <= 1e-12)
        removed = sum(v <= 1e-11 for v in z)
        require(removed == pivot["discarded"])
        width -= removed
    if width:
        size += width
        blocks.append(size)
        reason = "ambient_rank" if size == a["basis"] else "requested"
        require(reason == "ambient_rank" or len(blocks) == 64)
    else:
        reason = "numerical_deflation"
    require(1 <= len(blocks) == info["completed"] <= 64)
    require(size == info["rank"] <= a["basis"] and info["termination"] == reason)
    equal(replayed["blocks"], blocks)
    require(HEX.fullmatch(info["basis_hash"]) and info["basis_hash"] == replayed["basis_hash"])
    closure, other = number(info["closure_residual"]), number(replayed["closure"])
    require(min(closure, other) >= 0)
    near(other, closure, 1e-10)
    angles = replayed["projector_differences"]
    require(len(angles) == len(history) == len(D))
    require(all(number(v) >= 0 for v in angles))
    need = 2 if tag == "S" else 1
    first_by_rank = {}
    for index, (row, depth) in enumerate(zip(history, D)):
        actual = min(depth, len(blocks))
        rank = row["label_rank"]
        require(row["depth"] == depth and row["actual"] == actual)
        require(row["reached"] is (depth == actual))
        require(row["raw_rank"] == blocks[actual-1])
        require(type(rank) is int and seed_width <= rank <= row["raw_rank"])
        require(0 <= number(row["galerkin"]) < 1e-9)
        e = row["roots"]
        require(len(e) == min(rank, need+1) and all(number(x) >= -1e-9 for x in e))
        require(e == sorted(e))
        for name in ERR:
            require(len(row[name]) == len(e) and all(number(v) >= 0 for v in row[name]))
        if index:
            old = history[index-1]
            require(rank >= old["label_rank"] and row["raw_rank"] >= old["raw_rank"])
            require(all(x <= y+1e-9 for x, y in zip(e, old["roots"])))
            if actual == old["actual"]:
                require(rank == old["label_rank"])
                for x, y in zip(e, old["roots"]):
                    near(x, y)
        if len(e) >= need:
            first_by_rank.setdefault(rank, row)
    chosen = [first_by_rank[r] for r in sorted(first_by_rank)[-2:]]
    drift, depths = None, []
    if len(chosen) == 2:
        depths = [v["actual"] for v in chosen]
        require(depths[0] < depths[1])
        drift = max(abs(x-y) for x, y in zip(chosen[0]["roots"][:need],
                                             chosen[1]["roots"][:need]))
    last = history[-1]
    archive = replayed["archived"]
    require(set(archive["errors"]) == set(ERR))
    archival = []
    for name in ERR:
        values = archive["errors"][name]
        require(len(values) == len(last["roots"]))
        for i, (x, y) in enumerate(zip(values, last[name])):
            require(number(x) >= 0)
            near(x, y)
            stem = f"{tag}_ARCHIVE_{name}_{i}_"
            if (x < STABLE) != (y < STABLE):
                archival.append(stem+"SENSITIVE")
            if i < need and x >= STABLE:
                archival.append(stem+"RESIDUAL")
    equal(archive["flags"], archival)
    flags = replayed["flags"]
    main = flags[:len(flags)-len(archival)]
    equal(flags, main+archival)
    require(main == sorted(set(main)))
    allowed = {tag+"_"+s for s in ("PIVOT_SENSITIVE", "CLOSURE_SENSITIVE",
               "LABEL_SENSITIVE", "PROJECTOR_SENSITIVE", "CUTOFF_AMBIGUOUS")}
    require((tag+"_CLOSURE_SENSITIVE" in main) == ((closure < STABLE) != (other < STABLE)))
    require((tag+"_PROJECTOR_SENSITIVE" in main) == (max(angles) > 1e-5))
    if tag+"_PIVOT_SENSITIVE" in main:
        require(any(abs(x-1e-11) <= 1e-12 for p in info["pivots"] for x in p["singular"]))
    for name in ERR:
        for i, x in enumerate(last[name]):
            stem = f"{tag}_{name}_{i}_RESIDUAL"
            allowed.update((stem, stem+"_SENSITIVE"))
            changed = stem+"_SENSITIVE" in main
            if changed:
                require(abs(x-STABLE) <= 1e-9)
            require((stem in main) == (i < need and ((x >= STABLE) != changed)))
    require(set(main) <= allowed)
    count("sectors")
    return last, drift, depths


def paths(a):
    path = a["path"]
    require(len(path) == len(D))
    for i, depth in enumerate(D):
        phases = {k: a["trial_paths"][k][i] for k in K}
        e = phases["S"]["roots"]
        v = e[0]
        s = e[1]-v if len(e) > 1 else None
        j, t = (phases[k]["roots"][0]-v for k in ("J", "T"))
        expected = dict(depth=depth, vacuum=v, s=s, j=j, t=t,
                        actual={k: phases[k]["actual"] for k in K},
                        DS_J=2*s/j if s is not None and j > 0 else None,
                        DS_T=3*s/t if s is not None and t > 0 else None,
                        ratio=2*t/(3*j) if min(j, t) > 0 else None)
        equal(path[i], expected)
        count("depths")


def dipole(a, valid):
    ref = a["reference"]
    modes, ix, p = ref["modes"], ref["indices"], ref["probes"]
    blank = dict(status="UNCOVERED", dimension=None)
    z, y = p.get("scalar_dipole"), p.get("vacuum_dipole")
    if not valid or len(ix["S"]) < 2 or not z or not y or not z["weights"]:
        return blank
    ground, scalar = (modes[i] for i in ix["S"][:2])
    candidates = {}
    for i in ix["L1"]:
        cid = modes[i]["cluster"]
        if cid > scalar["cluster"]:
            candidates.setdefault(cid, []).append(i)
    if not candidates:
        return blank
    cid = min(candidates)
    group = candidates[cid]
    line = min(modes[i]["E"] for i in group)
    strength = sum(z["weights"][i] for i in group)
    leak = y["norm"]/z["norm"]
    edge = max(m["E"] for m in modes if m["cluster"] == cid)+TOL
    _, covered = coverage(a, edge)
    clean = all(not m["cut"] and max(m["errors"].values()) < TOL
                for m in modes if m["E"] <= line+TOL)
    delta = line-scalar["E"]
    ok = clean and covered and delta > TOL and strength > .5 and leak < .25
    return dict(status="DIAGNOSTIC" if ok else "INCONCLUSIVE",
                dimension=(scalar["E"]-ground["E"])/delta if ok else None,
                weight=strength, leakage_ratio=leak, replica_covered=covered)


def assess(a):
    modes, ix = reference(a)
    require(all(set(a[k]) == set(K) for k in ("trial_paths", "termination", "replay")))
    connected = a["connected"]
    require(set(connected) == {"S", "J", "T", "Tpair"})
    for k, p in connected.items():
        tag = "T" if k == "Tpair" else k
        probe(p, len(a["trial_paths"][tag][-1]["roots"]))
    paths(a)
    final = a["path"][-1]
    flags, diagnostics = [], {}
    for k in K:
        last, drift, depths = replay(a, k)
        need = 2 if k == "S" else 1
        if len(last["roots"]) < need:
            flags.append(k+"_MISSING")
            continue
        target = last["roots"][:need]
        closed = a["termination"][k]["closure_residual"] < STABLE
        residual = max(last["H"][:need])
        if not closed and (drift is None or drift >= STABLE):
            flags.append(k+"_DRIFT")
        if residual >= STABLE:
            flags.append(k+"_RESIDUAL")
        if any(max(last[z][:need]) >= STABLE for z in ERR[1:]):
            flags.append(k+"_SYMMETRY")
        hits = ix[k]
        diffs = [abs(modes[i]["E"]-v) for i, v in zip(hits[:need], target)]
        if len(diffs) < need:
            flags.append(k+"_UNCOVERED")
        elif max(diffs) >= TOL:
            flags.append(k+"_MISMATCH")
        if len(hits) >= need:
            cid = modes[hits[need-1]]["cluster"]
            if sum(modes[i]["cluster"] == cid for i in hits) != (2 if k == "J" else 1):
                flags.append(k+"_MULTIPLET")
        if any(m["cut"] or max(m["errors"].values()) >= TOL
               for m in modes if m["E"] <= target[-1]+TOL):
            flags.append(k+"_REFERENCE_LABELS")
        w = connected[k]["weights"]
        diagnostics[k] = dict(closed=closed, actual=last["actual"], residual=residual,
                              drift=drift, drift_depths=depths,
                              discrepancy=max(diffs) if diffs else None,
                              connected=w[need-1] if w else None)
    equal(a["diagnostics"], diagnostics)
    ceiling = final["vacuum"]+max(final["j"], final["t"], final["s"] or 0.)
    counts, covered = coverage(a, ceiling+TOL)
    equal(a["coverage"], counts)
    if not covered:
        flags.append("REPLICA_COVERAGE")
    if abs(modes[0]["E"]-final["vacuum"]) >= TOL:
        flags.append("NONVACUUM")
    if min(final["j"], final["t"]) <= 0 or final["s"] is None or final["s"] <= 0:
        flags.append("GAP")

    # Crosschecks are populated using the initial assessment, before replay vetoes.
    eligible = not flags
    ref_flags = [x for x in a["flags"] if x.startswith("REFERENCE_")]
    permitted = {"REFERENCE_"+x+"_SENSITIVE" for x in ERR}
    permitted.update("REFERENCE_"+x+"_LABEL_SENSITIVE" for x in ERR[1:])
    require(ref_flags == sorted(set(ref_flags)) and set(ref_flags) <= permitted)
    flags.extend(ref_flags)
    for k in ("S", "T", "J"):
        flags.extend(a["replay"][k]["flags"])

    cross = {}
    if eligible:
        probes = a["reference"]["probes"]
        for k in ("S", "J", "T", "Tpair"):
            tag = "T" if k == "Tpair" else k
            pos = 1 if k == "S" else 0
            selected = ix[tag][pos]
            cid = modes[selected]["cluster"]
            group = [i for i in ix[tag] if modes[i]["cluster"] == cid]
            require(len(group) == (2 if tag == "J" else 1))
            rw, tw = probes[k]["weights"], connected[k]["weights"]
            u = sum(rw[i] for i in group) if rw is not None else None
            v = tw[pos] if tw is not None else None
            if k == "Tpair" or None not in (u, v):
                cross[k] = dict(trial=v, reference=u)
            if None in (u, v):
                flags.append(k+"_PROBE_MISSING")
            elif abs(v-u) > 1e-5*max(1., abs(u)):
                flags.append(k+"_WEIGHT")
        ground = modes[ix["S"][0]]["E"]
        s = modes[ix["S"][1]]["E"]-ground
        j, t = (modes[ix[k][0]]["E"]-ground for k in ("J", "T"))
        ratios = {"DS_J": 2*s/j if j > 0 else None,
                  "DS_T": 3*s/t if t > 0 else None,
                  "ratio": (t/3)/(j/2) if min(j, t) > 0 else None}
        for k, u in ratios.items():
            v = final[k]
            cross[k] = dict(trial=v, reference=u)
            if None in (u, v) or abs(v-u) > 1e-6*max(1., abs(u)):
                flags.append("SCALE_RATIO" if k == "ratio" else k+"_RATIO")
    equal(a["crosscheck"], cross)
    equal(a["flags"], flags)
    require(a["verified_low_modes"] is (not flags))
    equal(a["dipole"], dipole(a, not flags))
    count("sizes")


def quadrupole(a):
    q = a["quadrupoles"]
    full, pair = (a["connected"][k] for k in ("T", "Tpair"))
    x, y = full["norm"], pair["norm"]
    dot, density = number(q["dot"]), number(q["density_norm"])
    require(0 <= number(q["initial_defect"]) <= 1e-10 and density >= 0)
    near(x*x+y*y+2*dot, density*density)
    cosine = dot/(x*y) if x*y and full["weights"] and pair["weights"] else None
    require(cosine is None or abs(cosine) <= 1+1e-9)
    ref = a["reference"]

    def trial(p):
        return p["weights"][0] if p["weights"] else None

    def other(k):
        if not ref["indices"]["T"] or k not in ref["probes"]:
            require(not a["verified_low_modes"])
            return None
        w = ref["probes"][k]["weights"]
        return w[ref["indices"]["T"][0]] if w else None

    return [a["n"], q["initial_defect"], x, y, density, dot, cosine,
            trial(full), trial(pair), other("T"), other("Tpair")]


def tower(a):
    ref = a["reference"]
    modes, ix, p = ref["modes"], ref["indices"], ref["probes"]
    d = a["dipole"]
    prefix = [a["n"], a["verified_low_modes"], d["status"], d["dimension"]]
    z = p.get("scalar_dipole")
    if len(ix["S"]) < 2 or not z or not z["weights"]:
        return prefix + [None]*6
    w = z["weights"]
    ground, e = (modes[i]["E"] for i in ix["S"][:2])
    leak = p["vacuum_dipole"]["norm"]/z["norm"]
    lower = math.fsum(v for m, v in zip(modes, w) if m["E"] < e-TOL)

    def bound(k, unit):
        if not ix[k] or not a["verified_low_modes"]:
            return None
        omega = (modes[ix[k][0]]["E"]-ground)/unit
        if omega <= 0:
            return None
        mass = math.fsum(max(0., abs(m["E"]-e-omega)*math.sqrt(v)-m["errors"]["H"])**2
                         for m, v in zip(modes, w))
        return math.sqrt(mass/(1.+TOL))/(2.*omega)

    return prefix + [len(modes), math.fsum(w), lower, leak, bound("J", 2), bound("T", 3)]


HEADERS = {
    "dimensions": "N neutral_basis verified_low_modes flags depth2_matches s j t DeltaS_J DeltaS_T scale_ratio dipole_status dipole_dimension dipole_weight dipole_leakage covered_reference covered_replica",
    "depths": "N requested actual_S actual_J actual_T rank_S rank_J rank_T vacuum s j t DeltaS_J DeltaS_T scale_ratio",
    "diagnostics": "N sector completed stop rank closure recomputed_closure max_projector_difference residual drift max_abs_reference_error connected_weight connected_norm connected_weight_reference replay_flags drift_from drift_to",
    "cross-space": "N sector index actual_depth control_rank block_rank control_root block_root abs_difference tolerance consistent",
    "quadrupoles": "N initial_norm_QH_plus_Qpair norm_QH norm_Qpair norm_Qdensity inner_product cosine T_weight_full T_weight_pair reference_full reference_pair",
    "tower": "N verified_low_modes candidate candidate_DeltaS stored_modes stored_weight lower_weight vacuum_to_scalar_norm eta_J_numerical_lower_bound eta_T_numerical_lower_bound",
}


def tables(files, rows, block):
    out = {k: [h.split()] for k, h in HEADERS.items()}
    for a in rows:
        n, path = a["n"], a["path"]
        paths = a["trial_paths"]
        matches = []
        for k in K:
            phase = paths[k][1]
            target = block[n]["targets"][k]
            require(phase["depth"] == 2)
            for i in range(2 if k == "S" else 1):
                x, y = phase["roots"][i], target[i]
                diff, limit = abs(x-y), 2e-9*max(1., abs(y))
                ok = phase["label_rank"] == len(target) and diff <= limit
                matches.append(ok)
                out["cross-space"].append([n, k, i, phase["actual"], phase["label_rank"],
                                           len(target), x, y, diff, limit, ok])
                count("comparisons")
        for i, row in enumerate(path):
            out["depths"].append([n, row["depth"], *[row["actual"][k] for k in K],
                                  *[paths[k][i]["label_rank"] for k in K],
                                  *[row[k] for k in ("vacuum", "s", "j", "t", "DS_J", "DS_T", "ratio")]])
        end, d = path[-1], a["dipole"]
        out["dimensions"].append([n, a["basis"], a["verified_low_modes"], "|".join(a["flags"]),
             all(matches), *[end[k] for k in ("s", "j", "t", "DS_J", "DS_T", "ratio")],
             d["status"], d["dimension"], d.get("weight"), d.get("leakage_ratio"), *a["coverage"]])
        for k in K:
            info, alt = a["termination"][k], a["replay"][k]
            q = a["diagnostics"].get(k, {})
            out["diagnostics"].append([n, k, info["completed"], info["termination"],
                info["rank"], info["closure_residual"], alt["closure"],
                max(alt["projector_differences"]),
                *[q.get(z) for z in ("residual", "drift", "discrepancy", "connected")],
                a["connected"][k]["norm"], a["crosscheck"].get(k, {}).get("reference"),
                "|".join(alt["flags"]), *(q.get("drift_depths") or [None, None])])
        out["quadrupoles"].append(quadrupole(a))
        if "tower.csv" in files:
            out["tower"].append(tower(a))
    for key, expected in out.items():
        if key == "tower" and "tower.csv" not in files:
            continue
        stream = io.StringIO(newline="")
        csv.writer(stream, lineterminator="\n").writerows(expected)
        require(files[key+".csv"] == stream.getvalue().encode("utf-8-sig"))
        count("tables")
    return out


def report(files, tables):
    lines = files["control.md"].decode("utf-8").splitlines()
    require(lines[0] == "# S 的深度收敛和有限尺寸标度维数检验")
    require([x for x in lines if x.startswith("## ")] ==
            ["## 各通道的终止与残差", "## 未通过标记与数据", "## 解读限制"])

    def fmt(x, digits=6):
        return "—" if x is None else format(float(x), f".{digits}g")

    def line(row):
        return "| " + " | ".join(map(str, row)) + " |"

    def head(columns):
        return [line(columns), line(["---:"]*len(columns))]

    expected = head(["N", "中性基底维数", "低态核对", "深度 2 核对",
                     "Δ̂S(J)", "Δ̂S(T)", "ρ", "s", "j", "t"])
    markers = []
    for row in tables["dimensions"][1:]:
        n, dim, valid, flags, matched, s, j, t, dj, dt, ratio = row[:11]
        expected.append(line([n, dim, "通过" if valid else "未通过",
                              "一致" if matched else "不一致",
                              *map(fmt, (dj, dt, ratio, s, j, t))]))
        markers.append("- N = "+str(n)+"　"+(flags.replace("|", "、") or "无低态失败标记")
                       + ("" if matched else "，二层空间不一致"))
    expected += head(["N", "通道", "实际深度", "原始秩", "终止原因", "闭合余量",
                      "独立复算", "全 H 残差", "末步变化", "能级对照差", "连通权重"])
    for row in tables["diagnostics"][1:]:
        n, k, depth, why, rank, closure, other, _, res, drift, err, weight = row[:12]
        expected.append(line([n, k, depth, rank, why,
                              *[fmt(x, 4) for x in (closure, other, res, drift, err, weight)]]))
    require([s for s in lines if s.startswith("|")] == expected)
    require([s for s in lines if s.startswith("- N =")] == markers)


def plots(files, rows):
    require(files["control.pdf"].startswith(b"%PDF-"))
    require(files["control.pdf"].rstrip().endswith(b"%%EOF"))
    png = files["control.png"]
    require(png.startswith(b"\x89PNG\r\n\x1a\n") and png[12:16] == b"IHDR")
    require(png.endswith(b"IEND\xaeB`\x82"))
    heading = b"Singlet scalar    /    Small-shell convergence"
    require(heading in png and heading in files["control.pdf"])
    panels = decode(files["control-points.json"])
    specs = [
        ("Final ratios by verification status",
         [("J, pass", "DS_J", -1, True), ("T, pass", "DS_T", -1, True),
          ("J, flagged", "DS_J", -1, False), ("T, flagged", "DS_T", -1, False)]),
        ("Energy scales at the final depth",
         [("Verified", "ratio", -1, True), ("Flagged", "ratio", -1, False)]),
        ("Current normalization by requested depth",
         [(label, "DS_J", i, None) for label, i in (("Final", -1), ("8", 3), ("4", 2), ("2", 1))]),
        ("Stress normalization by requested depth",
         [(label, "DS_T", i, None) for label, i in (("Final", -1), ("8", 3), ("4", 2), ("2", 1))]),
    ]
    require(len(panels) == 4)
    for i, (panel, (title, specs_for_panel)) in enumerate(zip(panels, specs)):
        require(set(panel) == {"title", "series", "bounds", "xlim", "ylim"})
        require(panel["title"] == title and len(panel["series"]) == len(specs_for_panel))
        left, bottom, right, top = map(number, panel["bounds"])
        require(0 <= left < right <= 1 and 0 <= bottom < top <= 1)
        require((left+right < 1 if i % 2 == 0 else left+right > 1))
        require((bottom+top > 1 if i < 2 else bottom+top < 1))
        xmin, xmax = map(number, panel["xlim"])
        ymin, ymax = map(number, panel["ylim"])
        near(xmin, 3-.055*4, 1e-12)
        near(xmax, 7+.055*4, 1e-12)
        require(ymin < ymax)
        if i == 1:
            require(ymin < 1 < ymax)
        for group, (label, key, depth, status) in zip(panel["series"], specs_for_panel):
            points, missing = [], []
            for a in rows:
                x = a["n"]
                y = a["path"][depth][key]
                if y is None or (status is not None and a["verified_low_modes"] is not status):
                    missing.append(x)
                else:
                    require(xmin < x < xmax and ymin < number(y) < ymax)
                    points.append([x, float(y)])
            equal(group, dict(series=label, points=points, missing=missing))
            require(len(points)+len(missing) == 5)
            count("series")


def main():
    require(__debug__ and sys.flags.isolated and sys.dont_write_bytecode)
    require(len(sys.argv) == 3)
    bt, ct = sys.argv[1:]
    require(re.fullmatch(r"block[1-9][0-9]*", bt))
    require(re.fullmatch(r"control[1-9][0-9]*", ct))
    bg, cg = approvals()
    block = publication(bt, bg, bt)
    control = publication(ct, cg, bt)
    material = block_material(block, bg)
    rows = audit_rows(control, cg)
    for a in rows:
        assess(a)
    output = tables(control, rows, material)
    report(control, output)
    plots(control, rows)
    equal(COUNTS, dict(archives=2, audits=3, sizes=5, sectors=15, depths=50,
                       comparisons=20, tables=5+int("tower.csv" in control), series=14))
    return "PASS " + " ".join(f"{k}={v}" for k, v in COUNTS.items())


if __name__ == "__main__":
    try:
        warnings.simplefilter("error")
        result = main()
    except BaseException as exc:
        tb, line = exc.__traceback__, 0
        while tb:
            frame = tb.tb_frame
            if frame.f_globals is globals() and frame.f_code.co_name not in (
                    "require", "equal", "near", "optional", "number", "invalid"):
                line = tb.tb_lineno
            tb = tb.tb_next
        print(type(exc).__name__, line)
        sys.exit(1)
    print(result)
