"""Independent, read-only J/T full-H release verifier.

Trust roots are the dispatcher's authenticated local publication receipts.
Reconstruct producer and matrix-gate digests, exact moment pencils, orbital
traces, residuals, sensitivity budgets, controls and published tables.
No repository imports, network access, extraction or numerical reruns.
Prepared from authorized sources under blindness. No outcome files opened
and no scientific code executed during preparation.
"""

import contextlib
import csv
import hashlib
import io
import json
import math
import re
import stat
import sys
import warnings
import zipfile
from collections import namedtuple
from fractions import Fraction as Q
from pathlib import Path

BASE = "experiments/so3_deep/"
SCALE = BASE + "scales/"
NEUTRAL = "so3_deep/validation/neutral.py"
CONTACT = BASE + "residual/scalar_norm.cpp"
MC = "experiments/so3_mc/"
NEW = MC + "n12/"
TOL = Q(5, 10**9)
EPS = Q(1, 10**36)
CHECKS = ("component eigenpairs explicit full_action hankel joint_gram "
          "rank reference sensitivity trace").split()
FLAGS = ["-std=c++17", "-O3", "-mpopcnt", "-ffp-contract=off",
         "-fno-fast-math", "-fPIC", "-shared", "-Wl,-z,now"]
HEADER = ("N channel rank retained rank_status index E pair_vacuum gap r2 "
          "r2_alternate r2_explicit absolute_terms sensitivity status r "
          "r_over_gap explicit_depth2_H difference_squared_norms "
          "same_rank_and_energy matched").split()
SIZES = {
    "block": [[2, 3, 4, 5], [6, 7, 8], [9, 10, 11, 12]],
    "control": [[3, 4], [5, 6], [7]],
    "scales": [[3, 4, 5], [6, 7, 8], [9, 10, 11, 12]],
}
TAGS = {
    "block": ["bs_check4", "bm_check1", "bl_check1"],
    "scales": ["us_check1", "um_check1", "ul_check1"],
}
Group = namedtuple("Group", "tag ns primary jobs key job proof labels")
Publication = namedtuple("Publication", "plan sources groups files")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def pin(x):
    return type(x) is str and re.fullmatch("[0-9a-f]{64}", x) is not None


def unique(pairs):
    d = dict(pairs)
    assert len(d) == len(pairs)
    return d


def reject(_):
    raise ValueError


def finite_float(s):
    x = float(s)
    assert math.isfinite(x)
    return x


def parse(b):
    return json.loads(b, object_pairs_hook=unique, parse_constant=reject,
                      parse_float=finite_float)


def canonical(x):
    return json.dumps(x, sort_keys=True, allow_nan=False,
                      separators=(",", ":")).encode("ascii")


def worker_bytes(x):
    return (json.dumps(x, sort_keys=True, allow_nan=False) + "\n").encode("ascii")


def read(name, expected=None):
    parts = name.split("/")
    p = Path.cwd()
    for i, part in enumerate(parts):
        assert re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", part)
        assert ".." not in part and not part.endswith(".")
        p = p / part
        info = p.lstat()
        assert not stat.S_ISLNK(info.st_mode)
        assert not (getattr(info, "st_file_attributes", 0) & 0x400)
        assert (stat.S_ISREG if i == len(parts)-1 else stat.S_ISDIR)(info.st_mode)
    data = p.read_bytes()
    if expected is not None:
        assert pin(expected) and sha(data) == expected
    return data


def approval_paths(base, tag):
    return [base + prefix + tag + ext for prefix, ext in
            (("proofs/", ".json"), ("reviews/", ".json"), ("reviews/", ".md"))]


def publication(kind, ticket, links):
    assert ticket == kind + "1"
    base = BASE if kind == "block" else BASE + kind + "/"
    folder = "so3_deep" if kind == "block" else "so3_" + kind
    home = "scratch/" + folder + "/" + ticket + "/"
    title = kind.capitalize() + "-results.zip"
    receipt_name = base + ticket + ".json"
    receipt = read(receipt_name)
    rec = parse(receipt)
    assert set(rec) == {"schema", "ticket", "archive", "sha256", "sources", "count"}
    assert rec["schema"] == "so3-publication-receipt/2"
    assert rec["ticket"] == ticket and rec["archive"] == title
    assert type(rec["count"]) is int and pin(rec["sources"])
    archive = read(home + title, rec["sha256"])
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        names = z.namelist()
        assert len(names) == len(set(names)) == rec["count"]
        for info in z.infolist():
            assert info.filename == info.orig_filename and not info.is_dir()
            assert not info.flag_bits & 1 and info.compress_type == zipfile.ZIP_DEFLATED
            assert re.fullmatch(r"[A-Za-z0-9_./-]+", info.filename)
            assert all(v not in ("", ".", "..") for v in info.filename.split("/"))
            assert stat.S_ISREG(info.external_attr >> 16)
        manifest = z.read("sources.json")
        assert sha(manifest) == rec["sources"]
        m = parse(manifest)
        assert set(m) == {"schema", "sources", "groups", "files"}
        assert m["schema"] == "so3-publication/2"
        src, files = m["sources"], m["files"]
        assert all(pin(h) for h in [*src.values(), *files.values()])
        assert names == sorted([*files, "sources.json"])
        assert all(src[p] == h for p, h in links.items())

        def bound(p):
            return read(p, src[p])

        plan = parse(bound(base + "plan.json"))
        plan_md = bound(base + "plan.md")
        bound(BASE + "artifacts.py")
        bound(base + "publish_" + kind + ".py")
        stages = plan["stages"]
        tags = [k for k, v in stages.items() if "source" in v]
        assert len(tags) == len(m["groups"]) == 3
        assert tags == TAGS.get(kind, tags)
        groups, expected, fixed = [], set(), None
        for tag, ns, summary in zip(tags, SIZES[kind], m["groups"]):
            assert re.fullmatch("[a-z][a-z0-9_]{0,30}", tag)
            pb, ab, notes = map(bound, approval_paths(base, tag))
            proof, approval = parse(pb), parse(ab)
            assert proof["stage"] == approval["stage"] == tag
            assert proof["verified"] is True and approval["cleared"] is True
            assert approval["proof"] == sha(pb) and approval["review_sha256"] == sha(notes)
            assert pin(proof["calibration"])
            spec = stages[tag]
            primary = spec["source"]
            jobs = stages[primary]["jobs"]
            (key, job), = spec["jobs"].items()
            extra_jobs = {}
            if kind == "scales":
                gate = spec["matrix_gate"]
                middle = stages[gate]
                assert middle["matrix_source"] == primary and "source" not in middle
                extra_jobs = middle["jobs"]
                (mid, check), = extra_jobs.items()
                assert mid == tag[:2] + "mat" and key == tag[:2] + "verify"
                assert check["cases"] == dict(job["cases"], extra={})
                assert check["inputs"] == job["inputs"]
                assert check["entry"] == job["entry"] == "scale_audit"
                assert set(proof["records"]) == {primary, gate, tag}
            assert set(proof["jobs"]) == set(jobs) | set(extra_jobs) | {key}
            for evidence in proof["jobs"].values():
                assert all(pin(evidence[t]) for t in ("receipt", "runtime", "sha256"))
            if kind != "control":
                locked = proof["sources"]
                assert all(pin(h) for h in [*locked.values(), *proof["records"].values()])
                assert fixed is None or fixed == locked
                fixed = locked
                assert all(locked[p] == src[p] for p in locked.keys() & src.keys())
                assert job["cases"]["sizes"] == ns
            labels = sorted(k for k, v in jobs.items()
                            if v["cases"]["kind"] in ("pole", "anchor")) if kind == "block" else [key]
            assert summary == dict(stage=tag, sizes=ns, raw=labels if kind == "block" else key,
                                   calibration=proof["calibration"])
            for label in labels:
                assert re.fullmatch("[a-z][a-z0-9_]{0,30}", label)
                name = "raw/" + label + ".json"
                assert name not in expected and files[name] == proof["jobs"][label]["sha256"]
                expected.add(name)
            groups.append(Group(tag, ns, primary, jobs, key, job, proof, labels))
        assert {p for p in files if p.startswith("raw/")} == expected
        if kind == "scales":
            assert plan["schema"] == "so3-scales-plan/1"
            core = {SCALE + x for x in ("plan.md", "plan.json", "campaign.py", "bundle.py",
                    "proof.py", "reconstruct.py", "scale_worker.py", "scale_audit.py", "scale_norm.cpp")}
            core.update((CONTACT, NEUTRAL, BASE+"build_probes.py", BASE+"native1.json"))
            infrastructure = {MC + "blind.py", MC + "scale/run.py", "experiments/so3_ritz_v1/lifecycle.py",
                              *(NEW + x for x in ("engine.py", "batch.sh", "bundle.py", "dispatch.py"))}
            assert set(fixed) == core | infrastructure
            for p in fixed:
                read(p, fixed[p])
            allowed = core | set(links) | {BASE + "artifacts.py", SCALE + "publish_scales.py"}
            for tag in tags:
                allowed.update(approval_paths(SCALE, tag))
            assert set(src) == allowed
            assert plan["modules"] == {
                "stream": [SCALE + "scale_worker.py", SCALE + "scale_norm.cpp", CONTACT],
                "explicit": [SCALE + "scale_worker.py", NEUTRAL],
                "audit": [SCALE + "scale_audit.py"]}
            expected.update(("plan.md", "report.md", "scales.csv"))
            assert set(files) == expected
        data = {}
        for name in names:
            b = z.read(name)
            if name != "sources.json":
                assert sha(b) == files[name]
            if kind == "scales":
                assert read(home + name) == b
            if name in expected:
                data[name] = b
        if kind == "scales":
            assert data["plan.md"] == plan_md
            assert {p.name for p in Path(home).iterdir()} == {
                title, "sources.json", "plan.md", "raw", "scales.csv", "report.md"}
            assert {p.name for p in (Path(home) / "raw").iterdir()} == {
                g.key + ".json" for g in groups}
    links[receipt_name] = sha(receipt)
    return Publication(plan, src, groups, data)


def raw(pub, key):
    return pub.files["raw/" + key + ".json"]


def audit(pub, group):
    doc = parse(raw(pub, group.key))
    rows = doc["assessments"]
    assert doc["verified"] is True and doc["sizes"] == group.ns == [r["n"] for r in rows]
    assert sha(canonical(rows)) == doc["calibration"] == group.proof["calibration"]
    return doc


def trusted_inputs(block, control):
    prior, tests, sources = {"pole": {}, "anchor": {}}, {}, {}
    for g in block.groups:
        for label in g.labels:
            b = raw(block, label)
            doc = parse(b)
            case = g.jobs[label]["cases"]
            kind = case["kind"]
            assert doc["schema"] == "so3-block/2" and doc["label"] == label
            assert doc["case"] == case and label not in sources
            items = doc["rows"] if kind == "pole" else doc["document"]["points"]
            numbers = [x["matrix"]["n"] if kind == "pole" else x["n"] for x in items]
            assert numbers == case["sizes"] and set(numbers) <= set(g.ns)
            sources[label] = (dict(case, group=g.primary, proof=g.tag), sha(b))
            for n, x in zip(numbers, items):
                assert type(n) is int and n not in prior[kind]
                prior[kind][n] = x
    assert all(sorted(v) == list(range(2, 13)) for v in prior.values())
    for g in control.groups:
        for a in audit(control, g)["assessments"]:
            n = a["n"]
            assert type(n) is int and n not in tests
            assert a["verified_low_modes"] is (not a["flags"])
            tests[n] = {}
            for key in ("J", "T"):
                t = a["trial_paths"][key][1]
                term, replay = a["termination"][key], a["replay"][key]
                assert t["depth"] == a["path"][1]["depth"] == 2
                assert t["actual"] == a["path"][1]["actual"][key] == min(2, term["completed"])
                assert 1 <= t["actual"] <= 2 and len(replay["blocks"]) == term["completed"]
                assert replay["basis_hash"] == term["basis_hash"] and pin(term["basis_hash"])
                assert replay["blocks"][-1] == term["rank"]
                assert type(t["label_rank"]) is int and 1 <= t["label_rank"] <= t["actual"]
                assert len(t["roots"]) == len(t["H"]) == t["label_rank"]
                assert t["roots"] == sorted(t["roots"])
                assert all(type(x) is float and math.isfinite(x) for x in t["roots"] + t["H"])
                assert all(x >= 0 for x in t["H"])
                tests[n][key] = t
    assert sorted(tests) == list(range(3, 8))
    return prior, tests, sources


def verify_records(pub, group, seen):
    stages, proof = pub.plan["stages"], group.proof
    gate = stages[group.tag]["matrix_gate"]
    records = {}
    for stage in (group.primary, gate, group.tag):
        rec = parse(read(SCALE + "records/" + stage + ".json", proof["records"][stage]))
        assert rec["stage"] == stage and rec["cluster"] == "ResearchCluster"
        assert rec["directory"].endswith("/" + stage)
        assert re.fullmatch("[0-9a-f]{40}", rec["commit"])
        assert all(pin(rec[k]) for k in ("manifest", "source_tar", "archive"))
        assert set(rec["jobs"]) == set(stages[stage]["jobs"])
        for label, item in rec["jobs"].items():
            ev = proof["jobs"][label]
            assert set(ev) == {"sha256", "receipt", "runtime", "peak_kib", "cpu_seconds"}
            assert type(item["id"]) is int and item["id"] > 0 and item["id"] not in seen
            seen.add(item["id"])
            assert item["state"] == "COMPLETED" and item["exit_code"] == "0:0"
            assert item["partition"] == "normal" and item["cpus_per_task"] == "1"
            assert re.fullmatch("[a-zA-Z0-9.-]+", item["node"])
            assert pin(item["freeze"]) and item["receipt"] == ev["receipt"]
            assert 0 < ev["peak_kib"] <= stages[stage]["jobs"][label]["mem_gib"] * 1024**2
            assert 0 <= ev["cpu_seconds"] < 3800
        records[stage] = rec
    assert len({r["directory"].rsplit("/", 1)[0] for r in records.values()}) == 1
    return gate


def scale_rows(pub, sources):
    rows, seen = {}, set()
    for index, g in enumerate(pub.groups):
        stage = pub.plan["stages"][g.primary]
        assert stage.get("gate") == (pub.groups[index-1].tag if index else None)
        gate = verify_records(pub, g, seen)
        gate_key, = pub.plan["stages"][gate]["jobs"]
        doc = audit(pub, g)
        assert set(doc) == {"schema", "verified", "inputs", "sizes", "checks",
                            "calibration", "assessments"}
        assert doc["schema"] == "so3-scales-audit/1"
        assert worker_bytes(doc) == raw(pub, g.key)
        case = g.job["cases"]
        assert doc["checks"] == case["checks"] == CHECKS
        assert case["inputs"] == {k: v["cases"] for k, v in g.jobs.items()}
        assert sorted(g.job["inputs"]) == sorted(g.jobs)
        extra = {k: v for k, (v, h) in sources.items() if set(v["sizes"]) & set(g.ns)}
        assert case["extra"] == extra and not set(extra) & set(g.jobs)
        covered = {n: set() for n in g.ns}
        for r in doc["assessments"]:
            assert set(r) == {"n", "matrices", "metas", "states"}
            assert type(r["n"]) is int and r["n"] not in rows
            rows[r["n"]] = r
        hashes = {}
        for label, cfg in case["inputs"].items():
            leg = str(cfg.get("leg", "explicit"))
            explicit = leg == "explicit"
            assert leg in ("0", "1", "explicit") and g.jobs[label]["entry"] == "scale_worker"
            assert set(cfg) == ({"kind", "sizes"} if explicit else {"kind", "sizes", "leg"})
            assert cfg["kind"] == ("explicit" if explicit else "stream")
            assert cfg["sizes"] and sorted(set(cfg["sizes"])) == cfg["sizes"]
            values, meta = [], None
            for n in cfg["sizes"]:
                assert leg not in covered[n]
                covered[n].add(leg)
                values.append(rows[n]["matrices"][leg])
                current = rows[n]["metas"][leg]
                assert meta is None or meta == current
                meta = current
            locked = g.proof["sources"]
            if explicit:
                assert meta == {"source": locked[NEUTRAL]}
            else:
                assert set(meta) == {"source", "contact", "compiler", "library", "flags"}
                record = parse(read(BASE+"native1.json", locked[BASE+"native1.json"]))
                assert meta["flags"] == FLAGS == record["compiler"]["flags"]
                assert meta["compiler"] == record["compiler"]["compiler"]
                assert meta["library"] == record["images"]["scale_norm.so"]
                assert meta["source"] == locked[SCALE + "scale_norm.cpp"]
                assert meta["contact"] == locked[CONTACT]
            payload = dict(schema="so3-scales/1", case=cfg, label=label, meta=meta, rows=values)
            hashes[label] = sha(worker_bytes(payload))
            assert hashes[label] == g.proof["jobs"][label]["sha256"]
        marker = dict(schema="so3-matrices/1", sizes=g.ns, verified=True, inputs=hashes)
        assert sha(worker_bytes(marker)) == g.proof["jobs"][gate_key]["sha256"]
        assert doc["inputs"] == {**hashes, **{k: sources[k][1] for k in extra}}
        for n in g.ns:
            legs = {"0", "1", "explicit"} if n <= 7 else {"0", "1"}
            assert covered[n] == set(rows[n]["matrices"]) == set(rows[n]["metas"]) == legs
            for item in rows[n]["matrices"].values():
                assert set(item) == {"n", "J", "T"} and type(item["n"]) is int and item["n"] == n
    assert sorted(rows) == list(range(3, 13))
    return rows


def near(a, b, tol=TOL):
    assert abs(a-b) <= tol * max(1, abs(b))


def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def matrix(d):
    out = []
    for k in ("G", "B", "K"):
        assert type(d[k]) is list and len(d[k]) == 2
        for row in d[k]:
            assert type(row) is list and len(row) == 2
            assert all(type(v) is float and math.isfinite(v) for v in row)
            out.extend(map(Q, row))
    return out


def psd(a):
    # Exact Schur elimination on the symmetrized matrix plus the allowed shift.
    shift = TOL * max(1, *(abs(x) for row in a for x in row))
    a = [[(x+a[j][i])/2 + (shift if i == j else 0)
          for j, x in enumerate(row)] for i, row in enumerate(a)]
    while a:
        p, v = a[0][0], a[0][1:]
        assert p >= 0 and (p or not any(v))
        a = [[x - (v[i]*v[j]/p if p else 0) for j, x in enumerate(row[1:])]
             for i, row in enumerate(a[1:])]


def moment_weights(xs, rhs):
    # Solve the transposed Vandermonde system over the rationals.
    m = len(xs)
    a = [[Q(x**j) for x in xs] + [Q(rhs[j])] for j in range(m)]
    for j in range(m):
        k = next(i for i in range(j, m) if a[i][j])
        a[j], a[k] = a[k], a[j]
        a[j] = [x/a[j][j] for x in a[j]]
        for i in range(m):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return [r[-1] for r in a]


def traces(n, key, row):
    ell, u = (1 if key == "J" else 2), 2*n-1
    axis = [(t+1-n)**2 for t in range(u)]
    powers = [sum(x**j for x in axis) for j in range(ell+1)]
    probes, err, grids = {}, [Q(0)]*12, {}
    total_counts = set()
    for leg in ("0", "1"):
        start = 0 if leg == "0" else (2 if n == 3 and ell == 2 else 1)
        nodes = list(range(start, start+ell+1))
        raw = row["matrices"][leg][key]
        assert [r["t"] for r in raw] == nodes
        xs = [axis[t] for t in nodes]
        assert len(set(xs)) == ell+1
        weights = moment_weights(xs, powers)
        assert all(dot(weights, [x**j for x in xs]) == s for j, s in enumerate(powers))
        parts = []
        for t, item, w in zip(nodes, raw, weights):
            assert set(item) == {"G", "B", "K", "low", "t", "counts"}
            assert type(item["t"]) is int and set(item["low"]) == {"G", "B", "K"}
            total, sectors, rules, local, bits = item["counts"]
            assert all(type(v) is int and v > 0 for v in item["counts"])
            assert 53 <= bits <= 106 and rules == 8*n*(2*n*n+1)//3
            assert local == 8*min(t+1, u-t)**2
            total_counts.add(total)
            hi, lo = matrix(item), matrix(item["low"])
            part = [h+l for h, l in zip(hi, lo)]
            for j, (h, x) in enumerate(zip(hi, part)):
                assert Q(float(x)) == h
                a = abs(x.numerator)
                assert not a or (a//(a & -a)).bit_length() <= bits
                err[j] += abs(w*x)*Q(256, 2**bits)/(u if j < 4 else 1)
            near(part[5], part[6])
            near(part[8], part[6])
            near(part[9], part[7])
            if parts:
                for x, y in zip(part[:4], parts[0][:4]):
                    near(x, y)
            parts.append(part)
        grids[leg] = xs, parts
        probes[leg] = parts[0][:4] + [dot(weights, col) for col in list(zip(*parts))[4:]]
    assert len(total_counts) == 1
    xs, parts = grids["0"]
    for x, part in zip(*grids["1"]):
        w = moment_weights(xs, [x**j for j in range(ell+1)])
        for actual, col in zip(part, zip(*parts)):
            near(actual, dot(w, col))
    if n <= 7:
        d = row["matrices"]["explicit"][key]
        assert set(d) == {"G", "B", "K"}
        probes["explicit"] = matrix(d)
    for m in probes.values():
        assert m[0] > 0
        for i, j in ((1, 2), (5, 6), (9, 10), (1, 4), (3, 6), (5, 8), (7, 10)):
            near(m[i], m[j])
        for other in ("0", "explicit") if n <= 7 else ("0",):
            for x, y in zip(m, probes[other]):
                near(x, y)
        g, b, k = m[:4], m[4:8], m[8:]
        psd([g[:2], g[2:]])
        psd([k[:2], k[2:]])
        psd([g[:2]+b[:2], g[2:]+b[2:], b[::2]+k[:2], b[1::2]+k[2:]])
        if key == "J":
            near(g[0], Q(2*n*n*(n-1), 5*(n+2)*(n+3)))
    return probes, err


def rational(s):
    assert type(s) is str and str(Q(s)) == s
    return Q(s)


def energy(s):
    assert type(s) is str and math.isfinite(float(s))
    return Q(s)


def pencil(n, key, pole, anchor):
    u, levels, roots = 2*n-1, pole["levels"], anchor["roots"]
    vac = roots["vac2"]
    assert len(vac) == anchor["ranks"]["vac2"] == levels["pair"]["rank"] == 2
    assert energy(vac[0]) < energy(vac[1])
    assert len(levels["pair"]["roots"]) == 2
    for x, y in zip(vac, levels["pair"]["roots"]):
        near(energy(x), energy(y), Q(1, 10**43))
    if key == "J":
        v, a, b, duplicate, h = map(rational, anchor["moments"]["J"])
        assert b == duplicate and v == Q(2*n*n*(n-1), 5*(n+2)*(n+3))
        w, t, r = a*u, b*u**2, h*u**3
        initial, names = roots["J1"], roots["J2"]
        assert anchor["ranks"]["J1"] == 1
        kept = 0 if t == 0 else 1 + int((10**9+1)**2*w*w < (10**9-1)**2*v*t)
        assert kept == anchor["ranks"]["J2"] and len(names) == (2 if kept == 2 else 0)
    else:
        a = pole["matrix"]
        cols = a["columns"]
        assert len(cols) == len(set(cols))
        i, j = cols.index("T"), cols.index("DT")
        def pair(name):
            m = a[name]
            assert len(m) == len(cols) and all(len(row) == len(cols) for row in m)
            assert m[i][j] == m[j][i]
            return tuple(rational(m[x][y]) for x, y in ((i, i), (i, j), (j, j)))
        v, w, t = pair("G")
        h0, h1, h2 = pair("H")
        assert (h0, h1) == (u*v+w, u*w+t)
        assert list(map(rational, anchor["moments"]["T"])) == [v, w/u]
        r = h2-u*t
        initial, names = levels["stress1"]["roots"], levels["stress2"]["roots"]
        kept = 1 + int(v*t > w*w)
        assert levels["stress1"]["rank"] == 1
        assert levels["stress2"]["rank"] == len(names) == kept
        assert len(roots["T1"]) == 1
        near(energy(initial[0]), energy(roots["T1"][0]), Q(1, 10**43))
    det = v*t-w*w
    assert v > 0 and det >= 0 and len(initial) == 1
    assert u*v+w >= 0 and u*t+r >= 0 and (u*v+w)*(u*t+r) >= (u*w+t)**2
    near(energy(initial[0]), u+w/v, EPS)
    rank = max(1, kept)
    status = ("ZERO_IMAGE" if not t else "DEPENDENT" if not det else
              "CUTOFF" if kept == 1 else "FULL")
    if not det:
        assert v*r == w*t
    if rank == 2:
        # Vieta invariants of det(B-eG), independent of the eigenvector formula.
        a, b = (energy(x)-u for x in names)
        assert det > 0 and a < w/v < b
        near(a+b, (v*r-w*t)/det, EPS)
        near(a*b, (w*r-t*t)/det, EPS)
    else:
        if names:
            assert names == initial
        names = initial
    return (v, w, t, r), names, vac[0], kept, status


def reconstruct(n, key, row, prior):
    probes, err = traces(n, key, row)
    mu, names, vacuum, kept, reason = pencil(
        n, key, prior["pole"][n], prior["anchor"][n])
    v, w, t, r = mu
    truth = [v, w, w, t, w, t, t, r]
    for m in probes.values():
        for x, y in zip(m[:8], truth):
            near(x, y)
    for j in range(12):
        err[j] += abs(probes["0"][j]-probes["1"][j])
        for leg in ("0", "1"):
            if j < 8:
                err[j] += abs(probes[leg][j]-truth[j])
            if n <= 7:
                err[j] += abs(probes[leg][j]-probes["explicit"][j])
    rank, result = len(names), []
    for name in names:
        e = energy(name)-(2*n-1)
        det = v*t-w*w
        # Set <v|psi>=1 and solve the two metric constraints exactly.
        y = (v*e-w)/det if rank == 2 else Q(0)
        x = (1-w*y)/v if rank == 2 else Q(1)
        products = [x*x, x*y, y*x, y*y]
        z = dot(products, truth[:4])
        assert z > 0
        p = [a/z for a in products]
        shift = abs(dot(p, truth[4:])-e)
        assert shift < EPS
        defects = [(w-e*v)*x+(t-e*w)*y, (t-e*w)*x+(r-e*t)*y]
        factor = det if rank == 2 else Q(1)
        assert max(map(abs, defects[:rank]))*factor < EPS*max(1, factor*max(abs(x), abs(y)))
        coeff = [a*b for a in (e*e, -2*e, Q(1)) for b in p]
        values, masses = {}, []
        for leg, m in probes.items():
            near(dot(p, m[:4]), 1)
            near(dot(p, m[4:8]), e)
            terms = [a*b for a, b in zip(coeff, m)]
            values[leg] = sum(terms)
            masses.append(sum(map(abs, terms)))
            assert values[leg] == dot(p, m[8:])-2*e*dot(p, m[4:8])+e*e*dot(p, m[:4])
        scale = max(Q(1), *masses)
        budget = dot(list(map(abs, coeff)), err) + scale*(Q(1, 2**45)+2*shift+EPS)
        base = values["0"]
        near(values["1"], base)
        if n <= 7:
            for leg in ("0", "1"):
                near(values[leg], values["explicit"], Q(1, 10**7))
        assert 0 <= budget <= TOL*scale
        assert all(a >= -budget and abs(a-base) <= budget for a in values.values())
        gap = float(energy(name)-energy(vacuum)) if rank == 2 else None
        if gap is not None:
            approx = float(name)-float(vacuum)
            assert abs(gap-approx) <= 2e-12*max(1., abs(approx))
        width = math.sqrt(float(base)) if base > budget else None
        result.append(dict(E=name, gap=gap, r2=float(base), r2_alternate=float(values["1"]),
                           r2_explicit=float(values["explicit"]) if n <= 7 else None,
                           absolute_terms=float(scale), sensitivity=float(budget),
                           status="RESOLVED" if width is not None else "ROUNDOFF",
                           r=width, relative=width/gap if width is not None and gap and gap > 0 else None))
    state = dict(rank=rank, retained=kept, rank_status=reason, vacuum=vacuum, roots=result)
    assert canonical(state) == canonical(row["states"][key])
    return state


def tables(pub, prior, tests, rows):
    table = [HEADER]
    summary = [["N", "j₂", "rⱼ", "rⱼ/j₂", "t₂", "rₜ", "rₜ/t₂"], ["---:"]*7]
    for n in range(3, 13):
        row = rows[n]
        assert set(row["states"]) == {"J", "T"}
        line = [str(n)]
        for key in ("J", "T"):
            state = reconstruct(n, key, row, prior)
            rank = state["rank"]
            for i, root in enumerate(state["roots"]):
                h = error = same = matched = None
                if n in tests:
                    t = tests[n][key]
                    e = float(root["E"])
                    same = (t["label_rank"] == rank and i < len(t["roots"])
                            and abs(t["roots"][i]-e) <= 2e-9*max(1., abs(e)))
                    if same:
                        h = t["H"][i]
                        error = abs(h*h-root["r2"])
                        matched = error <= 1e-7*max(1., abs(root["r2"]))
                        assert matched
                table.append([n, key, rank, state["retained"], state["rank_status"], i,
                              root["E"], state["vacuum"], root["gap"], root["r2"],
                              root["r2_alternate"], root["r2_explicit"], root["absolute_terms"],
                              root["sensitivity"], root["status"], root["r"], root["relative"],
                              h, error, same, matched])
            first = state["roots"][0]
            line.extend("—" if first[k] is None else format(first[k], ".6g")
                        for k in ("gap", "r", "relative"))
        summary.append(line)
    assert all(len(r) == len(HEADER) for r in table)
    out = io.StringIO(newline="")
    csv.writer(out, lineterminator="\n").writerows(table)
    assert pub.files["scales.csv"] == out.getvalue().encode("utf-8-sig")
    report = pub.files["report.md"].decode("utf-8")
    expected = ["| " + " | ".join(r) + " |" for r in summary]
    assert [s for s in report.splitlines() if s.lstrip().startswith("|")] == expected
    parts = report.split("\n\n")
    assert len(parts) == 5 and parts[0] == "# 定标通道的完整能量残差"
    assert parts[2] == "\n".join(expected) and report.endswith("\n")
    assert all(k in parts[3] for k in ("retained", "rank", "ZERO_IMAGE", "DEPENDENT",
                                       "CUTOFF", "ROUNDOFF"))
    assert all(k in parts[4] for k in ("scales.csv", "raw", "N > 7", "plan.md"))


def main():
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
        raise RuntimeError
    assert Path(__file__).absolute() == Path.cwd() / SCALE / "verify_release.py"
    assert sys.argv[1:] == ["block1", "control1", "scales1"]
    links = {}
    block, control, scales = [publication(k, t, links) for k, t in
                              zip(("block", "control", "scales"), sys.argv[1:])]
    prior, tests, sources = trusted_inputs(block, control)
    rows = scale_rows(scales, sources)
    tables(scales, prior, tests, rows)
    for name, digest in links.items():
        read(name, digest)
    return "PASS archives=3 groups=9"


if __name__ == "__main__":
    try:
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()), warnings.catch_warnings():
            warnings.simplefilter("error")
            message = main()
    except BaseException as exc:
        tb, line = exc.__traceback__, 0
        while tb is not None:
            if tb.tb_frame.f_globals is globals():
                line = tb.tb_lineno
            tb = tb.tb_next
        print(type(exc).__name__, line)
        raise SystemExit(1) from None
    else:
        print(message)
