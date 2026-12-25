"""Blind, read-only filtered1 publication verifier. Authored without execution.
Trust anchors are the approved receipts and the pinned independent checker.
Vector-level replay remains sealed. Plot checks cover coordinates and file structure.
"""
import csv, importlib.util, io, math, re, sys, warnings, zipfile
from functools import cache
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
E, W, V = "experiments/so3_deep/", "experiments/so3_mc/", "so3_deep/validation/"
F, C, N = E+"filtered/", E+"control/", W+"n12/"
PIN = "58e0563beac0fe73892cf995b247a58e0e52831644a501453a4b02325a27afc2"
BASE = "530e0501015da220fef767360a6c44584986b151"
MOD = dict(trial=[C+"control_worker.py", V+"neutral.py", F+"ladder.py", F+"filters.py"],
           reference=[C+"control_worker.py", V+"independent.py"],
           audit=[C+"control_audit.py", V+"independent.py", V+"assess.py", V+"neutral.py",
                  F+"control_replay.py", F+"ladder.py", F+"filters.py"])
SUP = {W+"blind.py", N+"engine.py", N+"batch.sh"}


def checker():
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError
    assert sys.argv[1:] == ["filtered1"] and Path.cwd() == ROOT
    assert Path(__file__).resolve(strict=True) == ROOT/F/"verify_release.py"
    path = ROOT/C/"verify_release.py"
    assert path.resolve(strict=True) == path
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    spec = importlib.util.spec_from_file_location("_approved_control_checker", path)
    module = importlib.util.module_from_spec(spec)
    exec(compile(raw, str(path), "exec", dont_inherit=True), vars(module))
    module.read = cache(module.read)
    return module


def names(root, words):
    return {root+x for x in words.split()}


def pins(paths):
    return {k: v.digest(v.read(k)) for k in sorted(paths)}


def record(step, jobs, proof, extra, links, seen, node):
    path = F+"records/"+step+".json"
    raw = v.read(path)
    assert v.digest(raw) == proof["records"][step]
    rec = v.decode(raw)
    assert rec["stage"] == step and rec["cluster"] == "ResearchCluster"
    assert rec["directory"].endswith("/"+step) and re.fullmatch("[0-9a-f]{40}", rec["commit"])
    assert all(v.HEX.fullmatch(rec[k]) for k in ("manifest", "source_tar", "archive"))
    assert set(rec["jobs"]) == set(jobs)
    fixed, payload, result = proof["sources"], {}, {}
    for key, item in jobs.items():
        r, p = rec["jobs"][key], proof["jobs"][key]
        assert type(r["id"]) is int and r["id"] > 0 and r["id"] not in seen
        seen.add(r["id"])
        assert r["state"] == "COMPLETED" and r["exit_code"] == "0:0"
        assert r["partition"] == "normal" and r["cpus_per_task"] == "1"
        assert v.HEX.fullmatch(r["freeze"]) and r["receipt"] == p["receipt"]
        assert set(p) == {"sha256", "receipt", "runtime", "peak_kib", "cpu_seconds"}
        assert all(v.HEX.fullmatch(p[k]) for k in ("sha256", "receipt", "runtime"))
        assert 0 < v.number(p["peak_kib"]) <= item["mem_gib"]*1024**2
        assert 0 <= v.number(p["cpu_seconds"]) < 3800
        assert 0 < item["minutes"] <= 60 and 0 < item["mem_gib"] <= 12
        mode = "audit" if links else item["cases"]["kind"]
        files = {N+k.rsplit("/", 1)[1]: fixed[k] for k in MOD[mode]}
        files[N+"cases.json"] = v.digest(v.canonical(item["cases"])+b"\n")
        payload[key] = dict(entry=item["entry"], scope="control_review" if links else "control",
            reference=mode != "trial", files=files, inputs=links, interface="multi" if links else "none",
            expect=["audit.json"] if links else ["result.json", "states.npz"],
            mem_gib=item["mem_gib"], minutes=item["minutes"], nodes=None if mode=="reference" else node)
        if mode!="reference":
            assert r["node"].split(".")[0]==node
        result[key] = dict(root=rec["directory"], label=key, receipt=r["receipt"], slurm=str(r["id"]),
                           node=r["node"], freeze=r["freeze"], manifest=rec["manifest"], commit=rec["commit"])
    manifest = dict(format="so3-cluster/1", stage=step, commit=rec["commit"], base=BASE,
                    jobs=payload, supervisor={k: fixed[k] for k in SUP}, git=fixed | extra)
    assert v.digest(v.canonical(manifest)+b"\n") == rec["manifest"]
    return result


def approvals():
    plan = v.decode(v.read(F+"plan.json"))
    assert plan["schema"] == "so3-control-plan/1"
    v.equal(plan["modules"], MOD)
    node = plan["trial_node"]
    assert re.fullmatch(r"epyc[0-9a-z]+-[0-9]+-[0-9]+",node)
    stages = plan["stages"]
    tags = [k for k, x in stages.items() if "source" in x]
    assert len(tags) == 3 and len(stages) == 6
    shared = names(F, "plan.md plan.json campaign.py bundle.py proof.py check_order.py")
    shared |= {C+"plan.md"}.union(*MOD.values())
    fixed = pins(shared | SUP | {N+"bundle.py", N+"dispatch.py", W+"scale/run.py",
                                "experiments/so3_ritz_v1/lifecycle.py"})
    sources = shared | names(C, "control1.json publish_control.py tower.md tower.py")
    sources |= {F+"publish_filtered.py", E+"artifacts.py", E+"block1.json"}
    groups, previous, seen = [], {}, set()
    for i, (prefix, ns) in enumerate(zip(("fs", "fm", "fl"), ([3, 4], [5, 6], [7]))):
        tag, key = tags[i], prefix+"verify"
        assert re.fullmatch(prefix+r"_check[1-9][0-9]*", tag)
        source = tag.replace("_check", "")
        spec, primary = stages[tag], stages[source]
        assert spec["source"] == source and set(spec["jobs"]) == {key}
        assert primary.get("gate") == (tags[i-1] if i else None)
        expected = {}
        for n in ns:
            expected[prefix+"t"+str(n)] = dict(n=n, kind="trial")
            expected[prefix+"r"+str(n)] = dict(n=n, kind="reference", seed=2026121600+n)
        assert set(primary["jobs"]) == set(expected)
        for k, item in primary["jobs"].items():
            assert item["entry"] == "control_worker" and "inputs" not in item
            v.equal(item["cases"], expected[k])
        job = spec["jobs"][key]
        assert job["entry"] == "control_audit" and job["inputs"] == list(expected)
        v.equal(job["cases"], dict(sizes=ns, inputs=expected, checks=v.CHECKS,
                                   second_seeds={str(n): 2026121700+n for n in ns}))
        proofpath, gatepath = F+"proofs/"+tag+".json", F+"reviews/"+tag+".json"
        note, ordered = F+"reviews/"+tag+".md", F+"proofs/ordered_"+tag+".json"
        gate, p = v.decode(v.read(gatepath)), v.decode(v.read(proofpath))
        assert gate["stage"] == p["stage"] == tag and gate["cleared"] is p["verified"] is True
        assert gate["proof"] == v.digest(v.read(proofpath)) and v.read(note).strip()
        assert gate["review_sha256"] == v.digest(v.read(note))
        assert set(p["records"]) == {source, tag} and v.HEX.fullmatch(p["calibration"])
        assert set(p["jobs"]) == set(expected) | {key}
        v.equal(p["sources"], fixed)
        v.equal(v.decode(v.read(ordered)), dict(stage=tag, sizes=ns, ordered_replay=True,
                                                sources=pins({proofpath, F+"check_order.py"})))
        assert gate["ordered"] == v.digest(v.read(ordered))
        links = record(source, primary["jobs"], p, previous, {}, seen, node)
        record(tag, spec["jobs"], p, {F+"records/"+source+".json": p["records"][source]}, links, seen, node)
        previous = pins({proofpath, gatepath, note, ordered} | {F+"records/"+x+".json" for x in (source, tag)})
        sources.update((proofpath, gatepath, note, ordered))
        groups.append((tag, ns, key, p, expected))
    assert len(seen) == 13
    return groups, pins(sources)


def publication(groups, sources):
    folder, title = "scratch/so3_filtered/filtered1/", "Filtered-results.zip"
    rec = v.decode(v.read(F+"filtered1.json"))
    keys = set(("control.md control.png control.pdf control-points.json plan.md baseline.md "
                "dimensions.csv depths.csv diagnostics.csv cross-space.csv quadrupoles.csv "
                "tower.csv tower.md original.csv comparison.csv README.md").split())
    keys.update("raw/"+k+".json" for _, _, k, _, _ in groups)
    raw = v.read(folder+title)
    assert v.digest(raw) == rec["sha256"]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.namelist() == sorted(keys | {"sources.json"}) and not z.comment
        for e in z.infolist():
            assert e.orig_filename == e.filename and e.create_system == 3 and not e.flag_bits
            assert e.compress_type == zipfile.ZIP_DEFLATED and e.external_attr >> 16 == 0o100644
        manifest = z.read("sources.json")
        v.equal(rec, dict(schema="so3-publication-receipt/2", ticket="filtered1", archive=title,
                          sha256=v.digest(raw), sources=v.digest(manifest), count=len(keys)+1))
        assert manifest == v.read(folder+"sources.json")
        files = {k: z.read(k) for k in keys}
    meta = [dict(stage=s, sizes=ns, raw=k, calibration=p["calibration"]) for s, ns, k, p, _ in groups]
    v.equal(v.decode(manifest), dict(schema="so3-publication/2", sources=sources, groups=meta,
                                     files={k: v.digest(b) for k, b in files.items()}))
    assert all(b == v.read(folder+k) for k, b in files.items())
    for _, _, k, p, _ in groups:
        assert v.digest(files["raw/"+k+".json"]) == p["jobs"][k]["sha256"]
    for k, path in (("plan.md", F+"plan.md"), ("baseline.md", C+"plan.md"), ("tower.md", C+"tower.md")):
        assert files[k] == v.read(path)
    v.count("archives")
    return files


def checked(files, groups, block, filtered=False):
    rows = v.audit_rows(files, groups)
    for a in rows:
        v.assess(a)
        if filtered:
            for k in v.K:
                for row in a["trial_paths"][k]:
                    assert row["raw_rank"] == row["label_rank"]
                    assert max(row["L2"]+row["C2"]+row["PH"]) <= 1e-8
                for p in a["termination"][k]["pivots"]:
                    assert set(p) == set("depth singular scale relative discarded unfiltered correction".split())
                    x, y, d = p["unfiltered"], p["singular"], v.number(p["correction"])
                    assert len(x) == len(y) and x == sorted(x, reverse=True) and all(v.number(t) >= 0 for t in x)
                    assert 0 <= d < 1e-9 and math.dist(x, y) <= d+1e-12
                    v.equal(sum(t <= 1e-11 for t in x), p["discarded"])
    tables = v.tables(files, rows, block)
    v.report(files, tables)
    v.plots(files, rows)
    return tables["dimensions"]


def compare(files, old, new):
    fields = (2, 4, 8, 9, 10, 3)
    assert old[0] == new[0] and len(old) == len(new) == 6
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["N"]+[p+"_"+old[0][i] for p in ("original", "filtered") for i in fields])
    view = [["N", "原低态", "原 J", "原 T", "原 ρ", "追加低态", "追加 J", "追加 T", "追加 ρ"], ["---:"]*9]
    for n, (a, b) in enumerate(zip(old[1:], new[1:]), 3):
        assert a[0] == b[0] == n and a[1] == b[1]
        writer.writerow([n]+[r[i] for r in (a, b) for i in fields])
        row = [n]
        for r in (a, b):
            assert r[2] is (not r[3])
            row += ["通过" if r[2] else "未通过"]+["—" if x is None else format(float(x), ".7g") for x in r[8:11]]
        view.append(row)
    assert files["comparison.csv"] == stream.getvalue().encode("utf-8-sig")
    lines = files["README.md"].decode("utf-8").splitlines()
    expected = ["| "+" | ".join(map(str, r))+" |" for r in view]
    assert [s for s in lines if "|" in s] == expected
    assert lines[lines.index(expected[0]):][:len(view)] == expected


try:
    warnings.simplefilter("error")
    v = checker()
    bg, cg = v.approvals()
    fg, sources = approvals()
    block = v.block_material(v.publication("block1", bg, "block1"), bg)
    control = v.publication("control1", cg, "block1")
    filtered = publication(fg, sources)
    assert filtered["original.csv"] == control["dimensions.csv"]
    compare(filtered, checked(control, cg, block), checked(filtered, fg, block, True))
    v.equal(v.COUNTS, dict(archives=3, audits=6, sizes=10, sectors=30, depths=100,
                           comparisons=40, tables=11+int("tower.csv" in control), series=28))
except BaseException as exc:
    tb, line = exc.__traceback__, 0
    while tb:
        if tb.tb_frame.f_globals is globals():
            line = tb.tb_lineno
        tb = tb.tb_next
    print(type(exc).__name__, line)
    sys.exit(1)
print("PASS archives=3 stages=3 jobs=13 audits=6 sizes=10 comparisons=40 series=28")
