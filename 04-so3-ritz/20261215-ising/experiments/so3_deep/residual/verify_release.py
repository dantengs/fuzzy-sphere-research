"""Independent, read-only verification of the residual publication.

Trust anchors are the dispatcher's authenticated publication receipts.
The publication format provides SHA-256 bindings, not detached signatures.
No repository imports, Git operations, remote access, or intermediate files.
Prepared under blindness. No numerical data were opened or tests executed.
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
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

BASE = "experiments/so3_deep/"
RES = BASE + "residual/"
SPACES = ("one", "pair", "shared1", "shared2", "all1", "all2")
CHECKS = ("closure coefficients full_action hermitian independent_small "
          "joint_gram rotations sensitivity v2_pencil").split()
FLAGS = ["-std=c++17", "-O3", "-mpopcnt", "-ffp-contract=off",
         "-fno-fast-math", "-fPIC", "-shared", "-Wl,-z,now"]
HEADER = ("N space index E gap r2 r2_alternate r2_explicit absolute_terms "
          "sensitivity status r r_over_gap explicit_depth2_H "
          "difference_squared_norms same_rank_and_energy matched").split()
SIZES = {
    "block": [[2, 3, 4, 5], [6, 7, 8], [9, 10, 11, 12]],
    "control": [[3, 4], [5, 6], [7]],
    "residual": [[3, 4, 5], [6, 7, 8], [9, 10, 11, 12]],
}
STAGES = {
    "block": ["bs_check4", "bm_check1", "bl_check1"],
    "residual": ["rs_check3", "rm_check1", "rl_check1"],
}
TOL = 5e-9
EPS = F(1, 10**48)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def pin(s):
    return type(s) is str and re.fullmatch("[0-9a-f]{64}", s) is not None


def unique(pairs):
    out = dict(pairs)
    assert len(out) == len(pairs)
    return out


def reject(_):
    raise ValueError


def parse(b):
    return json.loads(b, object_pairs_hook=unique, parse_constant=reject)


def canon(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode("ascii")


def read(name):
    parts = name.split("/")
    p = Path.cwd()
    for i, part in enumerate(parts):
        assert re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", part)
        assert not part.endswith(".") and ".." not in part
        p = p / part
        info = p.lstat()
        assert not stat.S_ISLNK(info.st_mode)
        assert not (getattr(info, "st_file_attributes", 0) & 0x400)
        assert (stat.S_ISREG if i == len(parts)-1 else stat.S_ISDIR)(info.st_mode)
    return p.read_bytes()


def publication(kind, ticket, links):
    assert re.fullmatch(kind + r"[1-9][0-9]*", ticket)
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
    archive = read(home + title)
    assert sha(archive) == rec["sha256"]
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        names = z.namelist()
        assert len(names) == len(set(names)) == rec["count"]
        assert all(not x.is_dir() and x.orig_filename == x.filename
                   and not x.flag_bits & 1 for x in z.infolist())
        manifest = z.read("sources.json")
        assert sha(manifest) == rec["sources"]
        m = parse(manifest)
        assert set(m) == {"schema", "sources", "groups", "files"}
        assert m["schema"] == "so3-publication/2"
        src, files = m["sources"], m["files"]
        assert all(pin(h) for h in [*src.values(), *files.values()])
        assert names == sorted([*files, "sources.json"])
        assert all(src[k] == h for k, h in links.items())

        def bound(name):
            data = read(base + name)
            assert sha(data) == src[base + name]
            return data

        plan = parse(bound("plan.json"))
        plan_md = bound("plan.md")
        assert src[BASE + "artifacts.py"] == sha(read(BASE + "artifacts.py"))
        bound({"block": "publish_block.py", "control": "publish_control.py",
               "residual": "publish_norm.py"}[kind])
        stages = plan["stages"]
        tags = [k for k, v in stages.items() if "source" in v]
        assert len(tags) == len(m["groups"]) == 3
        assert tags == STAGES.get(kind, tags)
        assert all(re.fullmatch("[a-z][a-z0-9_]{0,30}", k) for k in tags)
        groups, expected, fixed = [], set(), None
        for tag, ns, group in zip(tags, SIZES[kind], m["groups"]):
            proof_bytes = bound("proofs/" + tag + ".json")
            proof = parse(proof_bytes)
            approval = parse(bound("reviews/" + tag + ".json"))
            notes = bound("reviews/" + tag + ".md")
            assert approval["stage"] == proof["stage"] == tag
            assert approval["cleared"] is True and proof["verified"] is True
            assert approval["proof"] == sha(proof_bytes)
            assert approval["review_sha256"] == sha(notes)
            assert pin(proof["calibration"])
            spec = stages[tag]
            primary = spec["source"]
            jobs = stages[primary]["jobs"]
            (key, job), = spec["jobs"].items()
            extra_jobs = {}
            if kind=="residual":
                middle = stages[spec["matrix_gate"]]
                assert middle["matrix_source"]==primary and len(middle["jobs"])==1
                extra_jobs = middle["jobs"]
                gate, = extra_jobs.values()
                assert gate["cases"]==dict(job["cases"],extra={})
                assert gate["inputs"]==job["inputs"] and gate["entry"]==job["entry"]
            assert set(proof["jobs"]) == set(jobs) | {key} | set(extra_jobs)
            for evidence in proof["jobs"].values():
                assert all(pin(evidence[k]) for k in ("sha256", "receipt", "runtime"))
            if kind != "control":
                assert set(proof["records"]) == {primary, tag} | ({spec["matrix_gate"]} if extra_jobs else set())
                assert all(pin(h) for h in proof["records"].values())
                locked = proof["sources"]
                assert all(pin(h) for h in locked.values())
                assert fixed is None or fixed == locked
                fixed = locked
                assert all(locked[p] == src[p] for p in locked.keys() & src.keys())
                assert all(locked[base + p] == src[base + p]
                           for p in ("plan.json", "plan.md", "campaign.py", "proof.py"))
                assert job["cases"]["sizes"] == ns
            if kind == "block":
                labels = sorted(k for k, v in jobs.items()
                                if v["cases"]["kind"] in ("pole", "anchor"))
                raw = labels
            else:
                labels, raw = [key], key
            assert group == dict(stage=tag, sizes=ns, raw=raw,
                                 calibration=proof["calibration"])
            for label in labels:
                assert re.fullmatch("[a-z][a-z0-9_]{0,30}", label)
                name = "raw/" + label + ".json"
                assert name not in expected
                assert files[name] == proof["jobs"][label]["sha256"]
                expected.add(name)
            groups.append((tag, primary, ns, jobs, key, job, proof, labels))

        if kind == "residual":
            assert plan["schema"] == "so3-norm-plan/1"
            assert [g[4] for g in groups] == ["rsverify", "rmverify", "rlverify"]
            locked_names = ("plan.md", "plan.json", "campaign.py", "bundle.py",
                            "proof.py", "norm_worker.py", "norm_audit.py",
                            "explicit_k.py", "scalar_norm.cpp", "reconstruct.py")
            for name in locked_names:
                assert sha(bound(name)) == fixed[RES + name]
            allowed = {RES + p for p in (*locked_names, "publish_norm.py")}
            allowed.update(links)
            allowed.update((BASE+"artifacts.py",BASE+"build_probes.py",BASE+"native1.json",
                            RES+"failures/rs2.json",RES+"archive_failure.py"))
            for name in (BASE+"build_probes.py",BASE+"native1.json",RES+"failures/rs2.json",RES+"archive_failure.py"):
                assert sha(read(name))==src[name]==fixed[name]
            assert groups[0][6]["jobs"]["rse"]["sha256"]==parse(read(RES+"failures/rs2.json"))["summary"]["rse"]["output"]
            for tag in tags:
                allowed.update(RES + p + tag + ext for p, ext in
                               (("proofs/", ".json"), ("reviews/", ".json"),
                                ("reviews/", ".md")))
            assert set(src) == allowed
            expected.update(("plan.md", "residuals.csv", "report.md"))
            assert set(files) == expected
        else:
            assert {p for p in files if p.startswith("raw/")} == expected

        data = {}
        for name in names:
            b = z.read(name)
            if name != "sources.json":
                assert sha(b) == files[name]
            if kind == "residual":
                assert read(home + name) == b
            if name in expected:
                data[name] = b
        if kind == "residual":
            assert data["plan.md"] == plan_md
            root = Path(home)
            assert {p.name for p in root.iterdir()} == {
                title, "sources.json", "plan.md", "report.md", "raw", "residuals.csv"}
            assert {p.name for p in (root / "raw").iterdir()} == {
                g[4] + ".json" for g in groups}
    links[receipt_name] = sha(receipt)
    return groups, data


def raw(data, key):
    return data["raw/" + key + ".json"]


def audit_document(data, group):
    tag, primary, sizes, jobs, key, job, proof, labels = group
    doc = parse(raw(data, key))
    rows = doc["assessments"]
    assert doc["verified"] is True
    assert doc["sizes"] == sizes == [r["n"] for r in rows]
    assert sha(canon(rows)) == doc["calibration"] == proof["calibration"]
    return doc


def inputs(block, control, residual):
    poles, sources, tests, rows = {}, {}, {}, {}
    for tag, primary, ns, jobs, key, job, proof, labels in block[0]:
        for label in labels:
            case = jobs[label]["cases"]
            if case["kind"] != "pole":
                continue
            b = raw(block[1], label)
            obj = parse(b)
            assert obj["schema"] == "so3-block/2" and obj["label"] == label
            assert obj["case"] == case
            assert [v["matrix"]["n"] for v in obj["rows"]] == case["sizes"]
            assert set(case["sizes"]) <= set(ns) and label not in sources
            sources[label] = (dict(group=primary, proof=tag, sizes=case["sizes"]), sha(b))
            for item in obj["rows"]:
                n = item["matrix"]["n"]
                assert n not in poles
                poles[n] = item
    assert sorted(poles) == list(range(2, 13))
    for group in control[0]:
        for a in audit_document(control[1], group)["assessments"]:
            n = a["n"]
            assert n not in tests and a["verified_low_modes"] == (not a["flags"])
            t = a["trial_paths"]["S"][1]
            assert t["depth"] == a["path"][1]["depth"] == 2
            assert t["actual"] == min(2, a["termination"]["S"]["completed"])
            assert t["actual"] == a["path"][1]["actual"]["S"]
            assert t["label_rank"] >= len(t["roots"])
            assert all(math.isfinite(x) for x in t["roots"])
            assert all(math.isfinite(x) and x >= 0 for x in t["H"])
            tests[n] = t
    assert sorted(tests) == list(range(3, 8))
    for group in residual[0]:
        tag, primary, ns, jobs, key, job, proof, labels = group
        doc = audit_document(residual[1], group)
        assert set(doc) == {"schema", "verified", "inputs", "sizes", "checks",
                            "calibration", "assessments"}
        assert doc["schema"] == "so3-norm-audit/1"
        case = job["cases"]
        assert doc["checks"] == case["checks"] == CHECKS
        assert case["inputs"] == {k: v["cases"] for k, v in jobs.items()}
        assert sorted(job["inputs"]) == sorted(jobs)
        extra = {k: v for k, (v, h) in sources.items() if set(v["sizes"]) & set(ns)}
        assert extra == case["extra"]
        hashes = {k: sources[k][1] for k in extra}
        covered = {n: set() for n in ns}
        for r in doc["assessments"]:
            assert set(r) == {"n", "matrices", "metas", "states"}
            assert type(r["n"]) is int and r["n"] not in rows
            rows[r["n"]] = r
        for label, cfg in case["inputs"].items():
            leg = str(cfg.get("leg", "exact"))
            exact = leg == "exact"
            assert cfg["kind"] == ("exact" if exact else "stream")
            assert leg in ("0", "1", "exact") and cfg["sizes"]
            values, meta = [], None
            for n in cfg["sizes"]:
                assert leg not in covered[n]
                covered[n].add(leg)
                values.append(rows[n]["matrices"][leg])
                current = rows[n]["metas"][leg]
                assert meta is None or meta == current
                meta = current
            source = "explicit_k.py" if exact else "scalar_norm.cpp"
            assert meta["source"] == proof["sources"][RES + source]
            if exact:
                assert set(meta) == {"source"}
            else:
                assert set(meta) == {"source", "compiler", "library", "flags"}
                record = parse(read(BASE+"native1.json"))
                assert meta["flags"] == FLAGS == record["compiler"]["flags"]
                assert meta["compiler"]==record["compiler"]["compiler"]
                assert meta["library"]==record["images"]["scalar_norm.so"]
            worker = dict(schema="so3-norm/1", case=cfg, label=label, meta=meta, rows=values)
            b = (json.dumps(worker, sort_keys=True, allow_nan=False) + "\n").encode("ascii")
            hashes[label] = sha(b)
            assert hashes[label] == proof["jobs"][label]["sha256"]
        assert doc["inputs"] == hashes
        for n in ns:
            wanted = {"0", "1", "exact"} if n <= 6 else {"0", "1"}
            assert covered[n] == set(rows[n]["matrices"]) == set(rows[n]["metas"]) == wanted
    assert sorted(rows) == list(range(3, 13))
    return poles, tests, rows


def near(x, y, tol=TOL):
    a, b = np.asarray(x, float), np.asarray(y, float)
    assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    assert np.all(abs(a-b) <= tol * np.maximum(1., abs(b)))


def matrix(raw_rows, width, rational):
    assert len(raw_rows) == width and all(len(v) == width for v in raw_rows)
    out = np.empty((width, width), dtype=object)
    for i, row in enumerate(raw_rows):
        for j, x in enumerate(row):
            if rational:
                assert type(x) is str and str(F(x)) == x
            else:
                assert type(x) is float and math.isfinite(x)
            out[i, j] = F(x)
    return out


def exact_psd(a):
    """Rational Schur complements, allowing genuine zero pivots."""
    assert np.array_equal(a, a.T)
    rank = 0
    while len(a):
        p, v = a[0, 0], a[1:, 0]
        a = a[1:, 1:]
        assert p >= 0
        if p:
            rank += 1
            a = a - np.outer(v, np.array([x/p for x in v], dtype=object))
        else:
            assert not any(v)
    return rank


def joint(m):
    g, b, k = m
    return np.block([[g, b], [b.T, k]])


def matrices(n, item, row):
    k, u = (n+1)//2, 2*n-1
    d = k+1
    rank = 2 if n == 3 else 2*k-1
    pole = item["matrix"]
    names = ["A"] + ["X"+str(i) for i in range(0, n, 2)] + ["T"]
    assert pole["n"] == n and pole["columns"] == names + ["D"+s for s in names]
    keep = [i for i in range(2*d+2) if i % (d+1) != d]
    full_g, full_h = [matrix(pole[p], 2*d+2, True) for p in ("G", "H")]
    for a in (full_g, full_h):
        assert np.array_equal(a, a.T)
        assert not any(a[np.ix_(keep, [d, 2*d+1])].flat)
    g, h = [a[np.ix_(keep, keep)] for a in (full_g, full_h)]
    b = h-u*g
    assert exact_psd(g) == rank and np.array_equal(b[:, :d], g[:, d:])
    assert g[0, 0] == F(6, (n+2)*(n+3))
    for i in range(k):
        x = u-4*i
        assert g[0, i+1] == g[0, 0]*F(2*x, n+1)
        for j in range(k):
            y = u-4*j
            covariance = g[i+1, j+1] - g[0, i+1]*g[0, j+1]/g[0, 0]
            assert covariance == F(6, n*(n+1))*(x*int(i == j)-F(2*x*y, n*(n+1)))
    legs = {}
    for leg in (["0", "1", "exact"] if n <= 6 else ["0", "1"]):
        r = row["matrices"][leg]
        exact = leg == "exact"
        assert r["n"] == n and set(r) == {"n", "G", "B", "K"} | (set() if exact else {"counts"})
        if not exact:
            total, sectors, rules, local = r["counts"]
            assert all(type(x) is int and x > 0 for x in r["counts"])
            assert rules == 8*n*(2*n*n+1)//3 and local == 8*(int(leg)+1)**2
        mats = tuple(matrix(r[p], 2*d, exact) for p in ("G", "B", "K"))
        legs[leg] = mats
        gg, bb, kk = mats
        for a in mats:
            z = np.asarray(a, float)
            assert np.isfinite(z).all()
            assert np.max(abs(z-z.T)) <= TOL*max(1., np.max(abs(z)))
            if exact:
                assert np.array_equal(a, a.T)
            for v, w in ((a[:, d], -a[:, 1]),
                         (a[:, 1:d].sum(axis=1), n*a[:, 0]),
                         (a[:, d+1:].sum(axis=1), n*a[:, d])):
                near(v, w)
                if exact:
                    assert np.array_equal(v, w)
        for x, y in ((gg, g), (bb, b), (bb+u*gg, h),
                     (gg[:, d:], bb[:, :d]), (bb[:, d:], kk[:, :d])):
            near(x, y)
            if exact:
                assert np.array_equal(x, y)
        near(gg[0, 0], F(6, (n+2)*(n+3)))
        near(bb[0, 0], -2*u*gg[0, 0]/(n+1))
        for a in (gg, kk, joint(mats)):
            z = np.asarray(a, float)
            assert np.linalg.eigvalsh((z+z.T)/2)[0] >= -TOL*max(1., np.max(abs(z)))
            if exact:
                exact_psd(a)
        z, w = np.asarray(gg, float), np.asarray(kk, float)
        ev, vec = np.linalg.eigh((z+z.T)/2)
        cutoff = 1e-11*max(1., np.max(abs(z)))
        assert np.max(abs(ev[:-rank])) <= cutoff < ev[-rank]
        assert np.max(abs(w @ vec[:, :-rank])) <= TOL*max(1., np.max(abs(w)))
        if exact:
            assert exact_psd(gg+kk) == rank
        for x, y in zip(mats, legs["0"]):
            near(x, y)
    if n <= 6:
        for x, y in zip(legs["1"], legs["exact"]):
            near(x, y)
    assert row["matrices"]["0"]["counts"][0] == row["matrices"]["1"]["counts"][0]
    return g, b, keep, legs


def designs(n):
    k, d = (n+1)//2, (n+1)//2+1
    eye = np.array([[F(int(i == j)) for j in range(2*d)] for i in range(2*d)],
                   dtype=object)
    shared, full = [eye[0]], list(eye[:k])
    for j in range(1, k-1):
        x = eye[j+1].copy()
        t = F(2*n-1-4*j, n*(n+1)//2-(2*n-1))
        x[0], x[1] = -n*t, t
        shared.append(x)
    both = shared + [np.roll(x, d) for x in shared]
    all2 = full + ([] if n == 3 else list(eye[d+1:d+k]))
    return dict(one=[eye[0]], pair=[eye[0], eye[d]], shared1=shared,
                shared2=both, all1=full, all2=all2)


def pencil(n, data, basis, g, b, keep):
    p = np.array(basis, dtype=object)
    rank = len(p)
    assert rank == data["rank"] == len(data["roots"]) == len(data["coefficients"])
    gram = p @ g @ p.T
    shifted = p @ b @ p.T
    assert exact_psd(gram) == rank
    s = np.asarray(gram, float)
    scale = np.sqrt(np.diag(s))
    correlation = s / np.outer(scale, scale)
    eig = np.linalg.eigvalsh(correlation)
    assert eig[0] > 1e-9*eig[-1]
    near(float(data["metric_ratio"]), eig[0]/eig[-1], 1e-11)
    q = np.linalg.solve(np.linalg.cholesky(correlation), np.diag(1/scale))
    reduced = q @ np.asarray(shifted, float) @ q.T
    roots = data["roots"]
    assert all(type(x) is str and D(x).is_finite() for x in roots)
    E = list(map(F, roots))
    assert E == sorted(E)
    near(E, np.linalg.eigvalsh((reduced+reduced.T)/2)+(2*n-1), 2e-10)
    coeff = []
    for col in data["coefficients"]:
        assert len(col) == len(keep)+2
        assert all(type(x) is str and D(x).is_finite() for x in col)
        assert all(not F(x) for j, x in enumerate(col) if j not in keep)
        coeff.append([F(col[j]) for j in keep])
    c = np.array(coeff, dtype=object)
    cg, cb = c @ g, c @ b
    assert max(abs(cg @ c.T - np.eye(rank, dtype=int)).flat) < EPS
    projection = p @ cg.T
    assert max(abs(gram-projection @ projection.T).flat) < F(1, 10**40)
    for i, energy in enumerate(E):
        e = energy-(2*n-1)
        defect = np.array([y-e*x for x, y in zip(cg[i], cb[i])], dtype=object)
        assert max(abs(p @ defect)) < F(1, 10**40)
    return E, c


def decimal_check(raw_row, column, energy, u, result, magnitude):
    """Independent decimal expansion of the three ordered quadratic forms."""
    def dec(x):
        if type(x) is float:
            return D.from_float(x)
        a, sep, b = x.partition("/")
        return D(a)/D(b) if sep else D(a)

    with localcontext() as ctx:
        ctx.prec = 230
        c = list(map(D, column))
        e = D(energy)-u
        def contract(name):
            return sum(x*y*dec(raw_row[name][i][j])
                       for i, x in enumerate(c) for j, y in enumerate(c))
        value = contract("K") + e*(e*contract("G")-2*contract("B"))
        target = D(result.numerator)/D(result.denominator)
        scale = D(magnitude.numerator)/D(magnitude.denominator)
        assert abs(value-target) <= D("1e-180")*max(D(1), scale)


def reconstruct(n, item, row):
    g, b, keep, legs = matrices(n, item, row)
    forms = {k: joint(v) for k, v in legs.items()}
    discrepancies = []
    for j, truth in enumerate((g, b, legs["exact"][2] if n <= 6 else None)):
        x, y = legs["0"][j], legs["1"][j]
        a = abs(x-y)
        if truth is not None:
            a = a + abs(x-truth) + abs(y-truth)
        discrepancies.append(a)
    error_form = joint(discrepancies)
    states = {}
    assert set(row["states"]) == set(SPACES)
    for name, basis in designs(n).items():
        data = item["levels"][name]
        energies, coeff = pencil(n, data, basis, g, b, keep)
        gap = energies[1]-energies[0] if len(energies) > 1 else None
        roots = []
        for i, (energy, c) in enumerate(zip(energies, coeff)):
            e = energy-(2*n-1)
            normal, diff = abs(c @ (g @ c)-1), abs(c @ (b @ c)-e)
            assert max(normal, diff) < EPS
            z = np.array([-e*x for x in c] + list(c), dtype=object)
            az = abs(z)
            values, terms = {}, {}
            for leg, form in forms.items():
                gg, bb, kk = legs[leg]
                near(c @ (gg @ c), 1)
                near(c @ (bb @ c), e)
                values[leg] = z @ (form @ z)
                terms[leg] = az @ (abs(form) @ az)
                decimal_check(row["matrices"][leg],
                              [data["coefficients"][i][j] for j in keep],
                              data["roots"][i], 2*n-1, values[leg], terms[leg])
            sq = values["0"]
            scale = max(F(1), terms["0"], terms["1"])
            budget = az @ (error_form @ az)
            budget += scale*(F(128, 2**52)+normal+2*diff+EPS)
            assert 0 <= budget <= F(5, 10**9)*scale
            assert all(v >= -budget and abs(v-sq) <= budget for v in values.values())
            assert abs(sq-values["1"])<=F(5,10**9)*max(1,abs(sq))
            if n<=6:
                for leg in ("0","1"):
                    assert abs(values[leg]-values["exact"])<=F(1,10**7)*max(1,abs(values["exact"]))
            resolved = sq > budget
            r = math.sqrt(float(sq)) if resolved else None
            relative = r/float(gap) if resolved and gap is not None and gap > 0 else None
            roots.append(dict(index=i, E=data["roots"][i], r2=float(sq),
                              r2_alternate=float(values["1"]),
                              r2_explicit=float(values["exact"]) if n <= 6 else None,
                              absolute_terms=float(terms["0"]), sensitivity=float(budget),
                              status="RESOLVED" if resolved else "ROUNDOFF",
                              r=r, relative=relative))
        states[name] = dict(gap=float(gap) if gap is not None else None, roots=roots)
    assert canon(states) == canon(row["states"])
    return states


def verify_tables(poles, tests, rows, files):
    table = [HEADER]
    summary = [["N", "s", "r₀", "rₛ", "r₀/s", "rₛ/s"], ["---:"]*6]
    for n in range(3, 13):
        states = reconstruct(n, poles[n], rows[n])
        for name in SPACES:
            part = states[name]
            for i, v in enumerate(part["roots"]):
                x = error = same = match = None
                if name == "shared2" and n in tests and i < 2:
                    t = tests[n]
                    energy = float(v["E"])
                    same = (t["label_rank"] == len(part["roots"]) and
                            i < len(t["roots"]) and
                            abs(t["roots"][i]-energy) <= 2e-9*max(1., abs(energy)))
                    if same:
                        x = t["H"][i]
                        error = abs(x*x-v["r2"])
                        match = error <= 1e-7*max(1., abs(v["r2"]))
                        assert match
                table.append([n, name, i, v["E"], part["gap"], v["r2"],
                              v["r2_alternate"], v["r2_explicit"], v["absolute_terms"],
                              v["sensitivity"], v["status"], v["r"], v["relative"],
                              x, error, same, match])
        primary = states["shared2"]
        a, b = primary["roots"][:2]
        values = [primary["gap"], a["r"], b["r"], a["relative"], b["relative"]]
        summary.append([str(n)] + ["—" if x is None else format(x, ".6g") for x in values])
    buf = io.StringIO(newline="")
    assert all(len(r) == len(HEADER) for r in table)
    csv.writer(buf, lineterminator="\n").writerows(table)
    assert files["residuals.csv"] == buf.getvalue().encode("utf-8-sig")
    report = files["report.md"].decode("utf-8")
    actual = [s for s in report.splitlines() if s.lstrip().startswith("|")]
    assert actual == ["| " + " | ".join(r) + " |" for r in summary]
    return len(rows), len(table)-1


def main():
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
        raise RuntimeError
    assert Path(__file__).absolute() == Path.cwd() / RES / "verify_release.py"
    block_ticket, control_ticket, residual_ticket = sys.argv[1:]
    links = {}
    block = publication("block", block_ticket, links)
    control = publication("control", control_ticket, links)
    residual = publication("residual", residual_ticket, links)
    poles, tests, rows = inputs(block, control, residual)
    sizes, count = verify_tables(poles, tests, rows, residual[1])
    return f"PASS archives=3 groups=9 sizes={sizes} rows={count}"


if __name__ == "__main__":
    try:
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()), warnings.catch_warnings():
            warnings.simplefilter("error")
            import numpy as np
            np.seterr(divide="raise", over="raise", invalid="raise", under="ignore")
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
