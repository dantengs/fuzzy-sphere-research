"""Blind, read-only extension1 publication verifier. Authored without execution.
Trust anchors are the approved local receipts and the pinned independent checker.
Encrypted vectors and the supplementary candidate-edge check remain separate.
Pre-dispatch maintenance for fx2: bind prior.py and its dependency filtered/proof.py.
"""
import ast
import importlib.util
import io
import json
import math
import re
import sys
import tarfile
import warnings
import zipfile
from hashlib import sha256
from pathlib import Path

E, W, V = "experiments/so3_deep/", "experiments/so3_mc/", "so3_deep/validation/"
X, F, C, N = E+"extension/", E+"filtered/", E+"control/", W+"n12/"
PIN = "58e0563beac0fe73892cf995b247a58e0e52831644a501453a4b02325a27afc2"
BASE = "530e0501015da220fef767360a6c44584986b151"
PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/extension.3jCyMJTj"
NODE = "example-node-384-4"
MOD = dict(trial=[C+"control_worker.py", V+"neutral.py", F+"ladder.py", F+"filters.py"],
           reference=[C+"control_worker.py", V+"independent.py"],
           audit=[C+"control_audit.py", V+"independent.py", V+"assess.py", V+"neutral.py",
                  F+"control_replay.py", F+"ladder.py", F+"filters.py"])
SUP = {W+"blind.py", N+"engine.py", N+"batch.sh"}


def checker():
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError
    root = Path.cwd()
    assert sys.argv[1:] == ["extension1"]
    assert Path(__file__).resolve(strict=True) == root/X/"verify_release.py"
    path = root/C/"verify_release.py"
    assert path.resolve(strict=True) == path and path.is_file()
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    spec = importlib.util.spec_from_file_location("_approved_control_checker", path)
    module = importlib.util.module_from_spec(spec)
    exec(compile(raw, str(path), "exec", dont_inherit=True), vars(module))
    return module


def names(root, words):
    return {root+k for k in words.split()}


def pins(paths):
    return {k: v.digest(v.read(k)) for k in sorted(paths)}


def encoded(obj):
    return v.canonical(obj)+b"\n"


def pretty(obj):
    return (json.dumps(obj, sort_keys=True, ensure_ascii=False, indent=2,
                       allow_nan=False)+"\n").encode()


def assignments(path):
    tree = ast.parse(v.read(path))
    return {s.targets[0].id: s.value for s in ast.walk(tree)
            if isinstance(s, ast.Assign) and isinstance(s.targets[0], ast.Name)}


def gate(home, source, tag, n):
    proof, review = home+"proofs/"+tag+".json", home+"reviews/"+tag+".json"
    note, ordered = home+"reviews/"+tag+".md", home+"proofs/ordered_"+tag+".json"
    p, g = v.decode(v.read(proof)), v.decode(v.read(review))
    assert p["stage"] == g["stage"] == tag and p["verified"] is g["cleared"] is True
    assert v.HEX.fullmatch(p["calibration"]) and v.read(note).strip()
    assert g["proof"] == v.digest(v.read(proof))
    assert g["review_sha256"] == v.digest(v.read(note))
    assert g["ordered"] == v.digest(v.read(ordered))
    v.equal(v.decode(v.read(ordered)), dict(stage=tag, sizes=[n], ordered_replay=True,
                                           sources=pins({proof, home+"check_order.py"})))
    v.equal(p["records"], {k: v.digest(v.read(home+"records/"+k+".json"))
                           for k in (source, tag)})
    return p, {proof, review, note, ordered}


def record(step, jobs, proof, links, seen, worker):
    r = v.decode(v.read(X+"records/"+step+".json"))
    assert r["stage"] == step and r["cluster"] == "ResearchCluster"
    assert r["directory"] == PARENT+"/"+step and r["timezone"] == "Asia/Shanghai"
    assert re.fullmatch("[0-9a-f]{40}", r["commit"]) and r["verifier"].isdigit()
    assert all(v.HEX.fullmatch(r[k]) for k in ("manifest", "source_tar", "archive"))
    assert set(r["jobs"]) == set(jobs) and r["python"] == "3.9.25"
    v.equal(r["packages"], dict(numpy="2.0.2", numba="0.60.0", llvmlite="0.43.0",
                                scipy="1.13.1", cryptography="36.0.1"))
    fixed, payload, result = proof["sources"], {}, {}
    data = {k: v.read(k) for k in SUP}
    for key, item in jobs.items():
        j, p = r["jobs"][key], proof["jobs"][key]
        assert type(j["id"]) is int and j["id"] > 0 and j["id"] not in seen
        seen.add(j["id"])
        assert j["state"] == "COMPLETED" and j["exit_code"] == "0:0"
        assert j["partition"] == "normal" and j["cpus_per_task"] == "1"
        assert j["receipt"] == p["receipt"] and v.HEX.fullmatch(j["freeze"])
        assert set(p) == {"sha256", "receipt", "runtime", "peak_kib", "cpu_seconds"}
        assert all(v.HEX.fullmatch(p[k]) for k in ("sha256", "receipt", "runtime"))
        assert 0 < v.number(p["peak_kib"]) <= item["mem_gib"]*1024**2
        assert 0 <= v.number(p["cpu_seconds"]) < 21660
        mode = "audit" if links else item["cases"]["kind"]
        if mode != "reference":
            assert j["node"].split(".")[0] == NODE
        files = {N+k.rsplit("/", 1)[1]: v.read(k) for k in MOD[mode]}
        files[N+"cases.json"] = encoded(item["cases"])
        data.update({"objects/"+v.digest(b): b for b in files.values()})
        payload[key] = dict(entry=item["entry"], scope="control_review" if links else "control",
            reference=mode != "trial", files={k: v.digest(b) for k, b in files.items()},
            inputs=links, interface="multi" if links else "none",
            expect=["audit.json"] if links else ["result.json", "states.npz"],
            mem_gib=item["mem_gib"], minutes=item["minutes"],
            nodes=None if mode == "reference" else NODE)
        lock = dict(format="so3-n12/1", label=key, stage=step, commit=r["commit"],
                    manifest=r["manifest"], job=payload[key], worker=worker,
                    python=r["python"], packages=r["packages"])
        assert v.digest(encoded(lock)) == j["freeze"]
        result[key] = dict(root=r["directory"], label=key, receipt=j["receipt"],
                           slurm=str(j["id"]), node=j["node"], freeze=j["freeze"],
                           manifest=r["manifest"], commit=r["commit"])
    extra = {X+"records/fx2.json": proof["records"]["fx2"]} if links else {}
    manifest = dict(format="so3-cluster/1", stage=step, commit=r["commit"], base=BASE,
                    jobs=payload, supervisor={k: fixed[k] for k in SUP}, git=fixed | extra)
    data["manifest.json"] = encoded(manifest)
    assert v.digest(data["manifest.json"]) == r["manifest"]
    stream = io.BytesIO()
    with tarfile.open(fileobj=stream, mode="w", format=tarfile.PAX_FORMAT) as archive:
        for name, raw in sorted(data.items()):
            member = tarfile.TarInfo(name)
            member.mode, member.size = 0o600, len(raw)
            archive.addfile(member, io.BytesIO(raw))
    assert v.digest(stream.getvalue()) == r["source_tar"]
    return result


def approvals():
    expected = dict(fxt8=dict(n=8, kind="trial"),
                    fxr8=dict(n=8, kind="reference", seed=2026121608))
    primary = {k: dict(entry="control_worker", minutes=210, mem_gib=32, cases=case)
               for k, case in expected.items()}
    cases = dict(sizes=[8], inputs=expected, checks=v.CHECKS, second_seeds={"8": 2026121708})
    audit = dict(fxverify=dict(entry="control_audit", minutes=360, mem_gib=52,
                               inputs=list(expected), cases=cases))
    stages = dict(fx2=dict(jobs=primary), fx_check2=dict(source="fx2", jobs=audit))
    v.equal(v.decode(v.read(X+"plan.json")), dict(schema="so3-control-plan/1",
            modules=MOD, stages=stages, trial_node=NODE))
    v.equal(v.decode(v.read(F+"plan.json"))["modules"], MOD)
    old, prior = gate(F, "fl1", "fl_check1", 7)
    shared = {C+"plan.md", F+"plan.md"}.union(*MOD.values())
    inherited = shared | names(F, "plan.json check_order.py proof.py")
    v.equal({k: old["sources"][k] for k in inherited}, pins(inherited))
    p, current = gate(X, "fx2", "fx_check2", 8)
    assert set(p) == {"verified", "stage", "jobs", "calibration", "records", "sources"}
    assert set(p["jobs"]) == set(expected) | {"fxverify"}
    config = names(X, "plan.md plan.json campaign.py bundle.py proof.py check_order.py large.py prior.py")
    infra = SUP | {N+"bundle.py", N+"dispatch.py", W+"scale/run.py",
                   "experiments/so3_ritz_v1/lifecycle.py"}
    v.equal(p["sources"], pins(infra | config | inherited | prior))
    engine = assignments(N+"engine.py")
    worker = v.digest(("SITE = "+repr(ast.literal_eval(engine["SITE"]))+"\n"+
                       ast.literal_eval(engine["WORKER"])).encode())
    seen = set()
    links = record("fx2", primary, p, {}, seen, worker)
    record("fx_check2", audit, p, links, seen, worker)
    assert len(seen) == 3
    sources = shared | config | current | names(C, "publish_control.py tower.md tower.py")
    sources |= names(X, "publish_extension.py records/fx2.json records/fx_check2.json")
    sources |= names(E, "artifacts.py block1.json study/check_edges.py")
    sources |= names(F, "proofs/fl_check1.json reviews/fl_check1.json")
    return [("fx_check2", [8], "fxverify", p, expected)], pins(sources)


def publication(groups, sources):
    folder, title = "scratch/so3_extension/extension1/", "Extra-shell.zip"
    receipt = v.read(X+"extension1.json")
    rec = v.decode(receipt)
    keys = {k+".csv" for k in v.HEADERS} | set(
        "README.md control.md plan.md baseline.md symmetry.md tower.md raw/fxverify.json".split())
    raw = v.read(folder+title)
    assert v.digest(raw) == rec["sha256"]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.namelist() == sorted(keys | {"sources.json"}) and not z.comment
        for e in z.infolist():
            assert e.orig_filename == e.filename and e.create_system == 3 and not e.flag_bits
            assert e.compress_type == zipfile.ZIP_DEFLATED and e.external_attr >> 16 == 0o100644
            assert not e.extra and not e.comment and e.date_time == (1980, 1, 1, 0, 0, 0)
        manifest = z.read("sources.json")
        assert manifest == v.read(folder+"sources.json")
        assert receipt == pretty(dict(schema="so3-publication-receipt/2", ticket="extension1",
            archive=title, sha256=v.digest(raw), sources=v.digest(manifest), count=len(keys)+1))
        files = {k: z.read(k) for k in keys}
    meta = [dict(stage=s, sizes=ns, raw=k, calibration=p["calibration"])
            for s, ns, k, p, _ in groups]
    assert manifest == pretty(dict(schema="so3-publication/2", groups=meta, sources=sources,
                                   files={k: v.digest(b) for k, b in files.items()}))
    assert all(b == v.read(folder+k) for k, b in files.items())
    for _, _, key, proof, _ in groups:
        assert v.digest(files["raw/"+key+".json"]) == proof["jobs"][key]["sha256"]
    for k, path in (("plan.md", X+"plan.md"), ("baseline.md", C+"plan.md"),
                    ("symmetry.md", F+"plan.md"), ("tower.md", C+"tower.md")):
        assert files[k] == v.read(path)
    v.count("archives")
    return files


def filtered(a):
    for k in v.K:
        for row in a["trial_paths"][k]:
            v.equal(row["raw_rank"], row["label_rank"])
            assert max(row["L2"]+row["C2"]+row["PH"]) <= 1e-8
        info = a["termination"][k]
        assert set(info) == set("termination completed rank closure_residual pivots basis_hash".split())
        for p in info["pivots"]:
            assert set(p) == set("depth singular scale relative discarded unfiltered correction".split())
            x, y, d = p["unfiltered"], p["singular"], v.number(p["correction"])
            assert len(x) == len(y) and x == sorted(x, reverse=True)
            assert all(v.number(t) >= 0 for t in x)
            assert 0 <= d < 1e-9 and math.dist(x, y) <= d+1e-12
            v.equal(sum(t <= 1e-11 for t in x), p["discarded"])


def markdown(files, tables):
    v.report(files, tables)
    tree = ast.parse(v.read(X+"publish_extension.py"))
    intro, = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant)
              and isinstance(n.value, str) and n.value.startswith("# N = 8 ")]
    assert files["README.md"] == intro.encode()
    body = assignments(C+"publish_control.py")["body"]
    lines = files["control.md"].decode().splitlines()
    cells = [s for s in lines if s.startswith("|")]
    marker, = [s for s in lines if s.startswith("- N =")]
    dynamic = iter(("\n".join(cells[:3]), "\n".join(cells[3:]), marker))
    parts = [ast.literal_eval(n) if isinstance(n, ast.Constant) else next(dynamic)
             for n in body.elts]
    assert next(dynamic, None) is None
    assert files["control.md"] == ("\n\n".join(parts)+"\n").encode()


try:
    warnings.simplefilter("error")
    v = checker()
    bg, _ = v.approvals()
    groups, sources = approvals()
    block_files = v.publication("block1", bg, "block1")
    files = publication(groups, sources)
    # block_material constructs comparison targets only for members of NS.
    v.NS = (8,)
    block = v.block_material(block_files, bg)
    rows = v.audit_rows(files, groups)
    v.equal([a["n"] for a in rows], [8])
    for a in rows:
        v.assess(a)
        filtered(a)
    tables = v.tables(files, rows, block)
    markdown(files, tables)
    v.equal(v.COUNTS, dict(archives=2, audits=1, sizes=1, sectors=3,
                           depths=10, comparisons=4, tables=6))
    v.equal(sources, pins(sources))
except BaseException as exc:
    tb, line = exc.__traceback__, 0
    while tb:
        if tb.tb_frame.f_globals is globals():
            line = tb.tb_lineno
        tb = tb.tb_next
    print(type(exc).__name__, line)
    sys.exit(1)
print("PASS archives=2 stages=2 jobs=3 audits=1 sizes=1 sectors=3 depths=10 comparisons=4 tables=6")
