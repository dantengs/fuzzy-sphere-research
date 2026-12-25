"""Independent offline verifier for boundary1 and paired1.

Run from the repository root using python -I -B -S.
No numerical replay, extraction, decryption, network or project imports.
"""
import ast
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
import warnings
import zipfile
from collections import Counter

ROOT = Path.cwd()
D = "experiments/so3_deep/"
M = "experiments/so3_mc/"
W = M + "n12/"
BASE = "530e0501015da220fef767360a6c44584986b151"
SIZES = ([3, 4], [5, 6], [7, 8], [9, 10, 11, 12])
HEX = r"[0-9a-f]{64}"
ENV = dict(python="3.9.25", packages={
    "numpy": "2.0.2", "numba": "0.60.0", "llvmlite": "0.43.0",
    "scipy": "1.13.1", "cryptography": "36.0.1"})
CUTS = (1e-8, 1e-7, 1e-9)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode("ascii")


def wire(x):
    return canon(x) + b"\n"


def pretty(x):
    return (json.dumps(x, sort_keys=True, indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n").encode()


def parse(b):
    def unique(pairs):
        obj = dict(pairs)
        assert len(obj) == len(pairs)
        return obj
    obj = json.loads(b.decode("utf-8"), object_pairs_hook=unique)
    canon(obj)
    return obj


def keys(obj, names):
    assert type(obj) is dict and set(obj) == set(names.split())


def paths(prefix, names):
    return {prefix + x for x in names.split()}


def local(name, directory=False):
    p = ROOT
    for part in name.split("/"):
        assert re.fullmatch(r"[A-Za-z0-9_.-]+", part)
        assert part not in (".", "..")
        p = p / part
        s = p.lstat()
        assert not stat.S_ISLNK(s.st_mode)
        assert not getattr(s, "st_file_attributes", 0) & 1024
    if directory:
        assert stat.S_ISDIR(s.st_mode)
        return p
    assert stat.S_ISREG(s.st_mode)
    return p.read_bytes()


def git(*args, data=b""):
    env = {k: v for k, v in os.environ.items()
           if not k.upper().startswith("GIT_")}
    env.update(GIT_NO_LAZY_FETCH="1", GIT_OPTIONAL_LOCKS="0",
               GIT_TERMINAL_PROMPT="0", GIT_ALLOW_PROTOCOL="")
    return subprocess.run(
        ["git", "--no-replace-objects", *args], cwd=ROOT,
        input=data, capture_output=True, check=True, env=env).stdout


def pinned(rev, names, src):
    assert re.fullmatch(r"[0-9a-f]{40}", rev)
    names = sorted(names)
    request = "".join(rev + ":" + p + "\n" for p in names).encode()
    stream = io.BytesIO(git("cat-file", "--batch", data=request))
    for p in names:
        oid, kind, length = stream.readline().split()
        assert re.fullmatch(rb"[0-9a-f]{40}", oid)
        assert kind == b"blob" and int(length) == len(src[p])
        assert stream.read(int(length)) == src[p]
        assert stream.read(1) == b"\n"
    assert not stream.read(1)


def archive(family, ticket, stamp, expected, counts):
    title = family.capitalize() + "-results.zip"
    folder = "scratch/so3_" + family + "/" + ticket
    assert {p.name for p in local(folder, True).iterdir()} == set(counts) | {title}
    data = local(folder + "/" + title)
    names = expected | set(counts) | {"sources.json"}
    receipt = parse(stamp)
    assert sha(data) == receipt["sha256"]
    assert data.startswith(b"PK\x03\x04") and data[-22:-18] == b"PK\x05\x06"
    files = {}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert not z.comment and z.namelist() == sorted(names)
        cursor = 0
        for m in z.infolist():
            assert m.orig_filename == m.filename and not m.is_dir()
            assert not (m.flag_bits or m.extra or m.comment)
            assert m.create_system == 3 and m.external_attr == 0o100600 << 16
            assert m.compress_type == zipfile.ZIP_DEFLATED
            assert m.date_time == (1980, 1, 1, 0, 0, 0)
            assert m.header_offset == cursor and m.file_size > 0
            cursor += 30 + len(m.filename) + m.compress_size
            files[m.filename] = z.read(m)
        assert cursor == z.start_dir
        assert len(data) == cursor + sum(46 + len(k) for k in names) + 22
    raw = files.pop("sources.json")
    assert stamp == pretty(dict(schema="so3-summary-receipt/1",
        ticket=ticket, study=family, archive=title, sha256=sha(data),
        sources=sha(raw), count=len(names)))
    index = parse(raw)
    keys(index, "schema family groups sources files")
    assert raw == pretty(index) and index["family"] == family
    assert index["schema"] == "so3-summary-tables/1"
    assert index["files"] == {k: sha(v) for k, v in files.items()}
    for name, sizes in counts.items():
        b = files[name]
        assert b == local(folder + "/" + name)
        assert b.startswith(b"\xef\xbb\xbf") and b.endswith(b"\n")
        reader = csv.reader(io.StringIO(b.decode("utf-8-sig"), newline=""),
                            strict=True)
        header = next(reader)
        assert header[0] == "N" and len(header) == len(set(header))
        actual = Counter()
        for row in reader:
            assert len(row) == len(header)
            actual[row[0]] += 1
        assert actual == Counter({str(n): c for n, c in enumerate(sizes, 3) if c})
    return files, index


def assessment(a, reports, paired):
    n = a["n"]
    if paired:
        keys(a, "n counts population report_sha256")
        rep = reports[n]
        assert sha(canon(rep)) == a["report_sha256"]
        assert len(rep["rows"]) == 48 and len(rep["replicates"]) == 2
        assert rep["checked_solves"] == {"S": 12644, "J": 12644}
        grid = [(d, c) for c in CUTS for d in range(1, 9)]
        assert [(r["depth"], r["cut"]) for r in a["population"]] == grid
        assert all(set(r["channels"]) == {"S", "J"} for r in a["population"])
        expected = [(d, c, m, "pooled") for m in ("joint", "fixed")
                    for d, c in grid]
        expected += [(8, CUTS[0], "joint", b) for b in ("first", "second")]
        ids = [f"seed{s}.g{i:03d}" for s in (492017263, 859133679)
               for i in range(64)]
        for r, spec in zip(rep["rows"] + rep["replicates"], expected):
            assert r["n"] == n
            assert tuple(r[k] for k in ("depth", "cut", "mode", "batch")) == spec
            deleted = r["statistics"]["deletions"]
            keys(deleted, "patterns")
            wanted = {"pooled": ids, "first": ids[:64], "second": ids[64:]}
            assert [x["id"] for x in deleted["patterns"]] == wanted[spec[-1]]
        c = a["counts"]
        t, p = c["strata"], c["reference_patterns"]
        assert type(t) is int and 1 <= t <= 3
        assert type(p) is int and p > 0
        assert c == dict(sectors=2, rows=50, deletions=6272,
            sector_solves=12644, reverse_solves=12644, canonical_ensembles=6322,
            control_sectors=48, paired_groups=128, sector_blocks=256,
            strata=t, reference_patterns=p, explicit_patterns=p if n <= 6 else 0,
            draw_ids=65536*t, sector_layers=256*t)
    else:
        keys(a, "n contact evidence comparison sensitivity replay rows")
        assert set(a["evidence"]) == set("SJT")
        for sector in a["evidence"].values():
            assert len(sector["legs"]) == 2
            for leg in sector["legs"]:
                assert ("base" in leg) == ("compressed" in leg) == (n <= 8)
        wanted = set()
        for cut in CUTS:
            for leg in (0, 1):
                for mode in ("parent", "inside", "outside", "total", "split"):
                    wanted.add((mode, None, cut, leg, None))
                if n >= 8:
                    wanted.update((None, "common", cut, leg, d) for d in range(1, 9))
            if n <= 8:
                wanted.update((None, k, cut, None, d)
                              for k in ("base", "plus2", "full") for d in range(1, 9))
        rows = a["rows"]
        actual = [tuple(r.get(k) for k in ("mode", "kind", "cut", "leg", "depth"))
                  for r in rows]
        assert len(actual) == len(wanted) and set(actual) == wanted
        assert all(set(r["channels"]) == set("SJT")
                   and r["estimates"]["n"] == n for r in rows)


def verify(family, ticket, mode):
    assert family in ("boundary", "paired") and ticket == family + "1"
    assert mode in ("pending", "committed")
    assert Path(git("rev-parse", "--show-toplevel").decode().strip()).resolve() == ROOT
    assert git("branch", "--show-current").strip() == b"codex/fuzzy-sphere-so3-mc"
    head = git("rev-parse", "HEAD").decode().strip()
    paired = family == "paired"
    home = D + family + "/"
    native = "native1" if paired else "native2"
    prefix = "paired" if paired else "border"
    first = ("qc3 qd1 qe1 qf1" if paired else "zc2 zd1 ze1 zf1").split()
    tags = [s[:2] + "_check" + s[2:] for s in first]
    counts = {"main.csv": [1]*10}
    counts.update({"all.csv": [50]*10, "deletions.csv": [128]*10} if paired else {
        "all.csv": [102]*5 + [150] + [78]*4,
        "effects.csv": [5]*10, "explicit.csv": [3]*6 + [0]*4})
    core = paths(M, "blind.py scale/run.py n12/engine.py n12/batch.sh "
                    "n12/bundle.py n12/dispatch.py")
    fixed = core | {D+"extension/large.py", "experiments/so3_ritz_v1/lifecycle.py"}
    fixed |= paths(home, "plan.md plan.json design.md build.py campaign.py "
                         "bundle.py proof.py verify_seals.py " + native + ".json")
    reviews = ("statistical-design partition joint ritz numerical1 technical1 synthetic3"
               if paired else "physics convention kernel control numerical1")
    fixed |= {home+"reviews/"+r+".md" for r in reviews.split()}
    fixed.add(home + ("preflight/qc1.json" if paired else "preflight/zc1.json"))
    modules = paths("so3_deep/capped/", "spectrum.py orbit.cpp")
    modules |= paths(D+"capped/", "explicit.py charges.py")
    modules.add("so3_deep/validation/neutral.py")
    if paired:
        modules |= paths("so3_deep/paired/", "paired.cpp measure.py joint.py solve.py")
        modules |= paths(home, "paired_worker.py paired_audit.py verify_ritz.py "
                              "check_joint.py exact_pattern.py check_draw.py "
                              "check_diagnostics.py decision.py")
    else:
        modules |= paths(home, "border_worker.py border_audit.py calc.py "
                              "boundary.cpp sweep.py contact.py evaluate.py check_rows.py")
        modules |= paths(D+"capped/", "cap_audit.py reconstruct.py")
    fixed |= modules
    if paired:
        fixed |= paths(home, "reviews/technical2.md preflight/qc2.json "
                             "reviews/matrix1.md reviews/matrix2.md reviews/matrix3.md reviews/matrix4.md "
                             "tests/matrix1.json tests/matrix2.json tests/matrix2.slurm.json tests/matrix3.json tests/matrix3.slurm.json "
                             "tests/matrix4.json tests/matrix4.slurm.json reviews/matrix4.json "
                             "synthetic.md test_slurm.py synthetic_matrix.py")
    evidence = {"records/"+s+".json" for s in first + tags}
    for tag in tags:
        evidence.update(("proofs/"+tag+".json", "reviews/"+tag+".json",
                         "reviews/"+tag+".md"))
        if not paired:
            evidence.add("proofs/nested_"+tag+".json")
        else:
            evidence.add("proofs/runtime_"+tag+".json")
    copied = {"evidence/"+x: home+x for x in evidence}
    copied.update({x: home+x for x in ("plan.json", "plan.md", "design.md")})
    public = fixed | set(copied.values()) | paths(
        D, "artifacts.py study/publish_extra.py study/summary_tables.py")
    if not paired:
        public |= paths(home, "check_nested.py nested_gate.py")
    else:
        public |= paths(home, "runtime_probe.py reviews/technical3.md")
    stamp = home + ticket + ".json"
    assert bool(git("ls-tree", head, "--", stamp)) == (mode == "committed")
    src = {p: local(p) for p in public | {stamp}}
    pinned(head, public | ({stamp} if mode == "committed" else set()), src)
    pinned(BASE, core, src)
    hashes = {p: sha(src[p]) for p in public}
    pins = {p: hashes[p] for p in fixed}
    if paired:
        receipt = parse(src[home+"tests/matrix4.json"])
        scheduler = parse(src[home+"tests/matrix4.slurm.json"])
        assert receipt["passed"] is True and receipt["code"]==0
        assert receipt["messages"]==["PASS fixtures 2580 sector solves 36 rejected"]
        assert receipt["slurm"]==scheduler["JobId"] and scheduler["ExitCode"]=="0:0"
        assert scheduler["JobState"]=="COMPLETED" and scheduler["CPUs/Task"]=="1"
        assert all(pins[p]==h for p,h in receipt["sources"].items())
        pinned(receipt["commit"],set(receipt["sources"]),src)
        assert parse(src[home+"reviews/matrix4.json"])==dict(
            cleared=True, receipt=pins[home+"tests/matrix4.json"],
            scheduler=pins[home+"tests/matrix4.slurm.json"],
            review=pins[home+"reviews/matrix4.md"])
    plan = parse(src[home+"plan.json"])
    keys(plan, "schema modules stages")
    stages = plan["stages"]
    assert plan["schema"] == "so3-"+family+"-plan/1"
    assert list(stages) == [s for pair in zip(first, tags) for s in pair]
    assert {p for v in plan["modules"].values() for p in v} == modules
    labels = [k for s in stages.values() for k in s["jobs"]]
    assert len(labels) == len(set(labels))
    assert all(re.fullmatch(r"[a-z][a-z0-9_]{0,30}", k) for k in labels)
    expected = set(copied) | {"raw/"+k+".json" for k in labels}
    files, index = archive(family, ticket, src[stamp], expected, counts)
    assert index["sources"] == hashes
    assert all(files[k] == src[p] for k, p in copied.items())

    build = parse(src[home+native+".json"])
    units = {p for p in modules if p.endswith(".cpp")}
    pinned(build["commit"], units | {home+"build.py"}, src)
    assert build["schema"] == "so3-native/1" and build["ticket"] == native
    assert build["identical_builds"] == 2 and build["builder"] == pins[home+"build.py"]
    assert build["inputs"] == {p: pins[p] for p in units}
    lib = family+".so"
    assert set(build["images"]) == {lib} and re.fullmatch(HEX, build["images"][lib])
    parent, build_name = build["remote"].rsplit("/", 1)
    assert build_name == native
    engine = ast.parse(src[W+"engine.py"])
    constants = {t.id: node.value.value for node in engine.body
                 if isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant)
                 for t in node.targets if isinstance(t, ast.Name)}
    worker = sha(("SITE = "+repr(constants["SITE"])+"\n"+constants["WORKER"]).encode())
    supervisor = {p: pins[p] for p in (M+"blind.py", W+"engine.py", W+"batch.sh")}
    groups, ids, receipts = [], set(), set()
    previous = None

    for primary, tag, ns in zip(first, tags, SIZES):
        prod, review = stages[primary], stages[tag]
        assert prod.get("gate") == previous and review["source"] == primary
        assert review.get("gate") == (None if paired else previous)
        (key, job), = review["jobs"].items()
        cases = job["cases"]
        assert cases["sizes"] == ns and sorted(job["inputs"]) == sorted(prod["jobs"])
        assert cases["inputs"] == {k: j["cases"] for k, j in prod["jobs"].items()}
        proofpath = home+"proofs/"+tag+".json"
        note = src[home+"reviews/"+tag+".md"]
        approval = parse(src[home+"reviews/"+tag+".json"])
        q = parse(src[proofpath])
        keys(q, "stage verified calibration jobs records sources")
        assert q["stage"] == approval["stage"] == tag
        assert q["verified"] is True and approval["cleared"] is True
        assert approval["proof"] == hashes[proofpath]
        assert note.strip() and approval["review_sha256"] == sha(note)
        assert q["sources"] == pins and re.fullmatch(HEX, q["calibration"])
        assert set(q["jobs"]) == set(prod["jobs"]) | {key}
        assert q["records"] == {s: hashes[home+"records/"+s+".json"]
                                for s in (primary, tag)}
        if not paired:
            nested = src[home+"proofs/nested_"+tag+".json"]
            checker = home+"check_nested.py"
            assert parse(nested) == dict(stage=tag, nested_replay=True, sizes=ns,
                sources={proofpath: hashes[proofpath], checker: hashes[checker]})
            assert sha(nested).encode("ascii") in note
        else:
            probe = src[home+"proofs/runtime_"+tag+".json"]
            assert sha(probe).encode("ascii") in note
            rt = parse(probe)
            keys(rt,"proof stage script payload reader jobs threads architecture producer_bits")
            assert rt["proof"] == hashes[proofpath] and rt["stage"] == tag
            assert rt["script"] == hashes[home+"runtime_probe.py"]
            assert re.fullmatch(HEX,rt["payload"]) and re.fullmatch("[0-9]+",rt["reader"])
            assert (rt["threads"],rt["architecture"],rt["producer_bits"]) == (1,"Haswell",64)
            assert set(rt["jobs"]) == set(q["jobs"])
            for name, entry in rt["jobs"].items():
                keys(entry,"runtime kernels mantissa")
                assert entry["runtime"] == q["jobs"][name]["runtime"]
                assert entry["kernels"] and all(re.fullmatch(HEX,x) for x in entry["kernels"])
                kind = cases["inputs"].get(name,{}).get("kind")
                assert entry["mantissa"] == (64 if kind in ("sample","reverse") else None)

        inputs, measurements, reports, metas, links = {}, {}, {}, {}, {}
        for step in (primary, tag):
            audit = step == tag
            setting = stages[step]
            record = parse(src[home+"records/"+step+".json"])
            keys(record, "commit stage manifest source_tar jobs timezone cluster "
                         "directory archive verifier python packages")
            assert record["stage"] == step and record["directory"] == parent+"/"+step
            assert record["cluster"] == "ResearchCluster" and record["timezone"] == "Asia/Shanghai"
            assert all(record[k] == v for k, v in ENV.items())
            assert record["verifier"].isdigit()
            assert all(re.fullmatch(HEX, record[k])
                       for k in ("manifest", "source_tar", "archive"))
            assert set(record["jobs"]) == set(setting["jobs"])
            bound = set(fixed)
            gate = setting.get("gate")
            if gate:
                bound |= {home+"records/"+s+".json"
                          for s in (gate, stages[gate]["source"])}
                bound |= {home+"proofs/"+gate+".json", home+"reviews/"+gate+".json",
                          home+"reviews/"+gate+".md"}
            if audit:
                bound.add(home+"records/"+primary+".json")
            pinned(record["commit"], bound, src)
            if gate and not paired:
                # Independent chronology check. The supplementary comparison
                # was in Git before the next wave froze its input.
                pinned(record["commit"],{home+"proofs/nested_"+gate+".json",
                                         home+"check_nested.py"},src)
            if gate and paired:
                pinned(record["commit"],{home+"proofs/runtime_"+gate+".json",
                                         home+"runtime_probe.py",home+"reviews/technical3.md"},src)
            jobs = {}
            for label, item in setting["jobs"].items():
                cfg = item["cases"].copy()
                kind = "audit" if audit else cfg["kind"]
                entry = prefix + ("_audit" if audit else "_worker")
                assert item["entry"] == entry
                paths_in = plan["modules"][kind]
                payload = {Path(p).name: pins[p] for p in paths_in}
                assert len(payload) == len(paths_in) and entry+".py" in payload
                if kind in ("sample", "reverse", "stream"):
                    payload.update(build["images"])
                    payload[native+".json"] = pins[home+native+".json"]
                if paired and audit:
                    cfg["hashes"] = metas
                payload["cases.json"] = sha(wire(cfg))
                jobs[label] = dict(entry=entry,
                    scope=family+("_review" if audit else "_trial"),
                    reference=kind not in ("sample", "stream"),
                    files={W+k: v for k, v in payload.items()},
                    inputs=links if audit else {}, interface="multi" if audit else "none",
                    expect=["audit.json"] if audit else
                           (["result.json", "raw.npz"] if paired else ["result.json"]),
                    mem_gib=item["mem_gib"], minutes=item["minutes"], nodes=None)
                j, ev = record["jobs"][label], q["jobs"][label]
                keys(ev, "sha256 receipt runtime peak_kib cpu_seconds")
                assert type(j["id"]) is int and j["id"] > 0 and j["id"] not in ids
                ids.add(j["id"])
                assert j["state"] == "COMPLETED" and j["exit_code"] == "0:0"
                assert j["partition"] == "normal" and j["cpus_per_task"] == "1"
                assert re.fullmatch(r"[A-Za-z0-9.-]+", j["node"])
                assert ev["receipt"] == j["receipt"] and j["receipt"] not in receipts
                receipts.add(j["receipt"])
                assert all(re.fullmatch(HEX, x) for x in
                           (j["freeze"], j["receipt"], ev["runtime"], ev["sha256"]))
                assert 0 < ev["peak_kib"] <= item["mem_gib"] * 2**20
                assert 0 <= ev["cpu_seconds"] < 28860
                freeze = dict(format="so3-n12/1", label=label, stage=step,
                    commit=record["commit"], manifest=record["manifest"],
                    worker=worker, job=jobs[label], **ENV)
                assert sha(wire(freeze)) == j["freeze"]
                raw = files["raw/"+label+".json"]
                assert sha(raw) == ev["sha256"]
                doc = parse(raw)
                if audit:
                    result = doc
                    continue
                inputs[label] = sha(raw)
                links[label] = dict(root=record["directory"], label=label,
                    receipt=j["receipt"], slurm=str(j["id"]), node=j["node"],
                    freeze=j["freeze"], manifest=record["manifest"], commit=record["commit"])
                meta = {k: v for k, v in payload.items()
                        if k not in (entry+".py", "cases.json")}
                metas[label] = meta
                expected_doc = dict(schema="so3-"+family+"/1", case=cfg,
                                    label=label, meta=meta, rows=doc["rows"])
                if paired:
                    h = doc["measurements"]
                    assert re.fullmatch(HEX, h)
                    measurements[label] = h
                    expected_doc["measurements"] = h
                    assert [r["n"] for r in doc["rows"]] == (
                        cfg["sizes"] if kind == "sample" else [])
                    for r in doc["rows"]:
                        assert r["n"] not in reports
                        reports[r["n"]] = r
                else:
                    assert [(r["n"], r["sector"]) for r in doc["rows"]] == [
                        (n, k) for n in cfg["sizes"] for k in cfg["sectors"]]
                    if kind == "stream":
                        for r in doc["rows"]:
                            assert r["parent"]["library"] == build["images"][lib]
                            assert r["parent"]["leg"] == cfg["leg"]
                assert canon(doc) == canon(expected_doc)
            manifest = dict(format="so3-cluster/1", stage=step, commit=record["commit"],
                base=BASE, jobs=jobs, supervisor=supervisor,
                git={p: hashes[p] for p in bound})
            assert sha(wire(manifest)) == record["manifest"]

        members = result["assessments"]
        assert [a["n"] for a in members] == ns
        assert sha(canon(members)) == q["calibration"]
        expected_audit = dict(schema="so3-"+family+"-audit/1", verified=True,
            inputs=inputs, sizes=ns, checks=cases["checks"],
            calibration=q["calibration"], assessments=members)
        if paired:
            assert sorted(reports) == ns
            expected_audit["measurements"] = measurements
        assert canon(result) == canon(expected_audit)
        for a in members:
            assessment(a, reports, paired)
        groups.append(dict(stage=tag, sizes=ns, raw=key, calibration=q["calibration"]))
        previous = tag

    assert canon(index["groups"]) == canon(groups)
    assert git("rev-parse", "HEAD").decode().strip() == head
    assert all(local(p) == b for p, b in src.items())
    print("PASS", family, mode, "archive",parse(src[stamp])["sha256"],"groups", len(groups), "jobs", len(ids),
          "sizes", 10, "tables", len(counts), "rows", sum(map(sum, counts.values())))


if __name__ == "__main__":
    try:
        warnings.filterwarnings("ignore")
        if not (__debug__ and sys.flags.isolated and sys.flags.no_site
                and sys.dont_write_bytecode):
            raise RuntimeError()
        verify(*sys.argv[1:])
    except BaseException as exc:
        tb = exc.__traceback__
        lines = []
        while tb:
            if tb.tb_frame.f_code.co_filename == __file__:
                lines.append(tb.tb_lineno)
            tb = tb.tb_next
        print("BLOCKED", type(exc).__name__, *lines)
        sys.exit(1)
