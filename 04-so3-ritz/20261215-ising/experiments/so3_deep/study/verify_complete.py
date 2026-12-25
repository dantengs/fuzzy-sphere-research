"""Independent, read-only complete-delivery verifier. Prepared without execution.
Run with python -I -B -S experiments/so3_deep/study/verify_complete.py complete1
Trust committed input receipts. Treat the new delivery receipt as a claim to check.
Review bodies remain unopened. Component scientific checks are outside this scope.
"""
import ast
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
from fractions import Fraction as Q
import re
import subprocess
import sys
import warnings
import zipfile

ROOT = Path.cwd()
BASE = Path("experiments/so3_deep")
HERE = BASE / "study"
MAIN, EXTRA, DIP = "S-study-2.0.0.zip", "Filtered-results.zip", "Dipole-results.zip"
CODE, TRIAL = "so3-spectrum-2.0.0.zip", "so3-symmetry-check-1.0.1.zip"
RAW, TITLE = "trial-output.zip", "S-dimensions.zip"
HEX = re.compile("[0-9a-f]{64}")
DEPTHS = (1, 2, 4, 8, 12, 16, 24, 32, 48, 64)
HEAD = ("N DeltaS_J2 DeltaS_T2 scale_T2_over_J2 s J2 T2 DeltaS_Jblock DeltaS_Tblock "
        "pair_J2 all2_J2 r0_over_s rS_over_s rJ_over_j2 rT_over_t2 "
        "rPairVac_over_j2 rPairVac_over_t2 deep_J deep_T deep_ratio "
        "verified_low_modes depth2_matches flags status_J2 status_T2 "
        "status_Jblock status_Tblock status_pair_J2 status_all2_J2").split()
CTRL = ("N neutral_basis verified_low_modes flags depth2_matches s j t DeltaS_J DeltaS_T "
        "scale_ratio dipole_status dipole_dimension dipole_weight dipole_leakage "
        "covered_reference covered_replica").split()
ADD = "DeltaS_J DeltaS_T scale_ratio verified_low_modes depth2_matches flags s j t".split()
SMOKE = ("N requested actual_S actual_J actual_T vacuum s j t DeltaS_J DeltaS_T "
         "scale_ratio r0 rS rJ rT verification").split()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canonical(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def pretty(x):
    return (json.dumps(x, ensure_ascii=False, sort_keys=True, indent=2,
                       allow_nan=False) + "\n").encode()


def decode(b):
    def unique(pairs):
        d = dict(pairs)
        assert len(d) == len(pairs)
        return d
    result = json.loads(b, object_pairs_hook=unique)
    canonical(result)
    return result


def read(p):
    assert not p.is_absolute() and ".." not in p.parts
    for a in (p, *p.parents):
        assert not a.is_symlink() and not getattr(a.lstat(), "st_file_attributes", 0) & 1024
    assert p.is_file() and p.resolve(strict=True) == ROOT / p
    return p.read_bytes()


def git(*args):
    env = dict(os.environ, GIT_OPTIONAL_LOCKS="0", GIT_NO_LAZY_FETCH="1", GIT_ALLOW_PROTOCOL="")
    return subprocess.run(["git", "--no-replace-objects", *args], cwd=ROOT, env=env,
                          stdin=subprocess.DEVNULL, capture_output=True, check=True,
                          timeout=30).stdout


def inputs(sources, receipt_path, receipt):
    assert git("branch", "--show-current").strip() == b"codex/fuzzy-sphere-so3-mc"
    rev = git("rev-parse", "--verify", "HEAD").strip().decode("ascii")
    assert re.fullmatch("[0-9a-f]{40,64}", rev)
    names = set(("study/complete.py artifacts.py study/study1.json study/verify_release.py "
                 "filtered/filtered1.json filtered/verify_release.py tower/tower1.json "
                 "tower/verify_release.py release2.json filtered/release3.json").split())
    names.update("filtered/" + k for k in (
        "portable1.json portable2_failed.json portable3.json portable3_job.json "
        "release_smoke.py collect_smoke.py smoke_trial.sh smoke_trial.py "
        "reviews/portable3.md reviews/portable3.json reviews/verified-filtered1.md").split())
    assert set(sources) == {(BASE / k).as_posix() for k in names}
    assert all(HEX.fullmatch(v) for v in sources.values())
    trusted = {}
    for k in sorted(names):
        p = BASE / k
        if "/reviews/" in k:
            continue  # Opaque provenance pins, no individual review access.
        if k in ("tower/verify_release.py", "filtered/smoke_trial.sh"):
            continue  # Outside the source-reading whitelist.
        b = read(p)
        assert sha(b) == sources[p.as_posix()]
        assert b == git("cat-file", "blob", rev + ":" + p.as_posix())
        trusted[k] = decode(b) if k.endswith(".json") else b
    key = receipt_path.as_posix()
    if git("ls-tree", rev, "--", key):
        assert receipt == git("cat-file", "blob", rev + ":" + key)
    assert git("rev-parse", "--verify", "HEAD").strip().decode() == rev
    return trusted


def unpack(raw, wanted, publication=None):
    wanted = set(wanted)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert not z.comment and raw[-22:-18] == b"PK\x05\x06"
        names = z.namelist()
        assert names == sorted(set(names))
        for e in z.infolist():
            k = e.filename
            assert e.orig_filename == k and not e.is_dir() and not e.flag_bits
            assert re.fullmatch("[A-Za-z0-9_./-]+", k) and ".." not in k and not k.startswith("/")
            assert e.compress_type == zipfile.ZIP_DEFLATED
            assert e.external_attr >> 16 == (0o100644 if publication else 0o100600)
        m = None
        if publication:
            tag, title, rec = publication
            assert rec["sha256"] == sha(raw)
            b = z.read("sources.json")
            m = decode(b)
            assert pretty(m) == b and m["schema"] == "so3-publication/2"
            assert set(m) == {"schema", "files", "sources", "groups"}
            assert "sources.json" not in m["files"]
            assert all(HEX.fullmatch(h) for h in m["files"].values())
            assert set(names) == set(m["files"]) | {"sources.json"}
            assert rec == dict(schema="so3-publication-receipt/2", ticket=tag,
                               archive=title, sha256=sha(raw), sources=sha(b), count=len(names))
            assert wanted <= set(m["files"])
        else:
            assert set(names) == wanted
        data = {k: z.read(k) for k in wanted}
        if m is not None:
            assert all(sha(b) == m["files"][k] for k, b in data.items())
        return m, data


def csvbytes(rows):
    stream = io.StringIO(newline="")
    assert all(len(r) == len(rows[0]) for r in rows)
    csv.writer(stream, lineterminator="\n").writerows(rows)
    return stream.getvalue().encode("utf-8-sig")


def table(b, header, sizes):
    rows = list(csv.reader(io.StringIO(b.decode("utf-8-sig"), newline=""), strict=True))
    assert rows[0] == header and len(set(header)) == len(header)
    assert [r[0] for r in rows[1:]] == list(map(str, sizes))
    assert csvbytes(rows) == b
    return {int(r[0]): dict(zip(header, r)) for r in rows[1:]}


def trial_rows(records):
    # Carry exact binary input fractions and round at binary64 operation boundaries.
    def rounded(x):
        return Q(float(x))

    result = [SMOKE]
    for record in records:
        paths, stops = record["paths"], record["termination"]
        assert set(paths) == set(stops) == set("SJT")
        assert type(record["dim"]) is int and record["dim"] > 0
        for k in "SJT":
            assert [v["depth"] for v in paths[k]] == list(DEPTHS)
            assert type(stops[k]["completed"]) is int and 1 <= stops[k]["completed"] <= 64
        for i, depth in enumerate(DEPTHS):
            a, b, c = [paths[k][i] for k in "SJT"]
            for k, state in zip("SJT", (a, b, c)):
                done = stops[k]["completed"]
                assert type(state["actual"]) is int and state["actual"] == min(depth, done)
                assert state["reached"] is (depth <= done)
                rank = state["label_rank"]
                assert type(rank) is int and 0 < rank == state["raw_rank"] <= record["dim"]
                assert len(state["roots"]) == len(state["H"]) == min(rank, 3 if k == "S" else 2)
                assert state["roots"] == sorted(state["roots"])
                assert all(type(v) in (int, float) and math.isfinite(v)
                           for v in state["roots"] + state["H"])
                assert min(state["H"]) >= 0
            roots = a["roots"]
            v = Q(roots[0])
            s = rounded(Q(roots[1]) - v) if len(roots) > 1 else None
            j, t = (rounded(Q(x["roots"][0]) - v) for x in (b, c))
            dj = 2*s/j if s is not None and j > 0 else None
            dt = rounded(3*s)/t if s is not None and t > 0 else None
            rho = rounded(t/3)/rounded(j/2) if t > 0 and j > 0 else None
            values = [None if x is None else float(x) for x in (s, j, t, dj, dt, rho)]
            assert all(x is None or math.isfinite(x) for x in values)
            result.append([record["n"], depth, a["actual"], b["actual"], c["actual"],
                           roots[0], *values, a["H"][0], a["H"][1] if s is not None else None,
                           b["H"][0], c["H"][0], "TRIAL_ONLY"])
    assert len(result) == 21
    return csvbytes(result)


def smoke(files, refs, sources, raw):
    assessment = decode(raw)
    assert assessment["sizes"] == [3, 4] and assessment["verified"] is True
    assert sha(canonical(assessment["assessments"])) == assessment["calibration"]
    records = [dict(n=x["n"], dim=x["basis"], paths=x["trial_paths"],
                    connected=x["connected"], termination=x["termination"],
                    quadrupoles=x["quadrupoles"]) for x in assessment["assessments"]]
    assert [x["n"] for x in records] == [3, 4]
    trial_hash, archive_hash = sha(canonical(records)), sha(files[RAW])
    receipts = [refs["filtered/portable1.json"], refs["filtered/portable3.json"]]
    assert receipts[1]["launch"] == refs["filtered/portable3_job.json"]
    jobs = []
    for entry, version in zip(receipts, ("1.0.0", "1.0.1")):
        launch, s, scheduler = entry["launch"], entry["status"], entry["slurm"]
        name = "so3-symmetry-check-" + version + ".zip"
        assert entry["digest"] == sha(canonical(s) + b"\n")
        assert s["job"] == launch["job"] and s["job"].isdigit()
        assert s["node"].split(".")[0] == launch["node"] == scheduler["NodeList"]
        assert s["archive"] == launch["pins"][name] and s["source"] == launch["pins"]["smoke_trial.py"]
        assert s["sizes"] == [3, 4] and s["rows"] == 20 and s["no_overwrite"] is True
        assert s["trial"] == trial_hash and s["zip_sha256"] == archive_hash
        assert scheduler["JobState"] == "COMPLETED" and scheduler["ExitCode"] == "0:0"
        assert scheduler["NumTasks"] == scheduler["CPUs/Task"] == scheduler["NumNodes"] == "1"
        jobs.append(s["job"])
    assert jobs == ["30070", "30137"]
    latest = receipts[1]["status"]
    assert latest["archive"] == sha(files[TRIAL]) and HEX.fullmatch(latest["sealed"])
    assert latest["source"] == sha(refs["filtered/smoke_trial.py"])
    assert receipts[1]["launch"]["pins"]["smoke_trial.sh"] == sources[(BASE / "filtered/smoke_trial.sh").as_posix()]
    failed = refs["filtered/portable2_failed.json"]
    assert failed["raw_preserved"] is failed["isolated"] is True and failed["digest"] == archive_hash
    assert failed["job"]["JobId"] == "30115" and failed["job"]["JobState"] == "FAILED"
    assert failed["job"]["ExitCode"] == "1:0" and failed["reason"] == "ModuleNotFoundError cryptography"
    _, payload = unpack(files[RAW], {"trial.json", "depths.csv"})
    assert payload["trial.json"] == (json.dumps(records, sort_keys=True, allow_nan=False) + "\n").encode()
    assert canonical(decode(payload["trial.json"])) == canonical(records)
    assert all(r["status"]["table"] == sha(payload["depths.csv"]) for r in receipts)
    assert payload["depths.csv"] == trial_rows(records)
    return dict(kind="trial-check", jobs=jobs, trial=trial_hash)


def joined(files, main, extra):
    original = table(main["DeltaS.csv"], HEAD, range(2, 13))
    before, after = [table(extra[k], CTRL, range(3, 8)) for k in ("original.csv", "dimensions.csv")]
    header = HEAD + ["filtered_" + k for k in ADD]
    lines, rows = [header], []
    for n, r in original.items():
        tail = [""] * len(ADD)
        if n in before:
            old, new = before[n], after[n]
            assert old["neutral_basis"] == new["neutral_basis"]
            for x in (old, new):
                assert x["verified_low_modes"] == str(not x["flags"])
                assert x["depth2_matches"] in ("True", "False")
                assert not x["flags"] or all(x["flags"].split("|"))
                assert all(not x[k] or math.isfinite(float(x[k])) for k in ADD[:3] + ADD[6:])
            assert [r[k] for k in HEAD[17:23]] == [old[k] for k in ADD[:6]]
            tail = [new[k] for k in ADD]
        else:
            assert all(r[k] == "" for k in HEAD[17:23])
        line = [r[k] for k in HEAD] + tail
        lines.append(line)
        if n > 2:
            rows.append(dict(zip(header, line)))
    assert files["DeltaS-all.csv"] == csvbytes(lines)
    return rows


def report(files, rows, template):
    def fmt(x):
        if not x:
            return "—"
        assert math.isfinite(float(x))
        return format(float(x), ".6g")

    def markdown(labels, data):
        return "\n".join("| " + " | ".join(r) + " |" for r in
                         [labels.split("|"), ["---:"]*8, *data])

    flag = {"True": "通过", "False": "未通过"}
    main, deep = [], []
    for r in rows:
        main.append([r["N"], *[fmt(r[k]) for k in HEAD[1:4] + HEAD[11:15]]])
        if 3 <= int(r["N"]) <= 7:
            deep.append([r["N"], flag[r["verified_low_modes"]], fmt(r["deep_J"]), fmt(r["deep_T"]),
                         flag[r["filtered_verified_low_modes"]],
                         *[fmt(r["filtered_" + k]) for k in ADD[:3]]])
    assert len(main) == 10 and len(deep) == 5
    _, j, t, rho, v0, vs, vj, vt = main[-1]
    dynamic = {
        1: f"**N = 12 的有限子空间估计**　按守恒流 J 定标为 {j}，按应力张量 T 定标为 {t}。"
           f"两种能量单位的比值 ρ 为 {rho}。不能据此给出连续极限的标度维数。",
        2: f"完整 H 的能量残差与能隙之比为真空 {v0}、S {vs}、J {vj}、T {vt}。"
           "这些比值衡量态内的能量分散。若残差与定标能隙相当，当前数值不能用来判定 S 是否相关。",
        6: markdown("N|原低态|原 J|原 T|追加低态|追加 J|追加 T|追加 ρ", deep),
        9: markdown("N|J 定标|T 定标|ρ|r₀/s|rₛ/s|rⱼ/j₂|rₜ/t₂", main)}
    # Only constant prose comes from the Git-bound template. Never execute its AST.
    function, = [x for x in ast.parse(template).body if isinstance(x, ast.FunctionDef) and x.name == "report"]
    body, = [x.value for x in function.body if isinstance(x, ast.Assign)
             and any(isinstance(t, ast.Name) and t.id == "body" for t in x.targets)]
    assert isinstance(body, ast.List)
    assert {i for i, x in enumerate(body.elts) if not isinstance(x, ast.Constant)} == set(dynamic)
    text = [dynamic[i] if i in dynamic else x.value for i, x in enumerate(body.elts)]
    assert files["README.md"] == ("\n\n".join(text) + "\n").encode()


def figures(files, rows):
    specs = [
        ("Short trial spaces", [("Current J", HEAD[1], rows), ("Stress tensor T", HEAD[2], rows)]),
        ("Energy widths in the short trial",
         [(label, key, rows) for label, key in zip(("Vacuum", "Scalar", "J", "T"), HEAD[11:15])])]
    for title, prefix, keys in (
        ("Original small-shell calculation", "", ("deep_J", "deep_T")),
        ("Small shells with symmetry projection", "filtered_", ("filtered_DeltaS_J", "filtered_DeltaS_T"))):
        groups = []
        for selected, suffix in (("True", ", pass"), ("False", ", flagged")):
            subset = [r for r in rows[:5] if r[prefix + "verified_low_modes"] == selected]
            if subset:
                groups.extend((label + suffix, key, subset) for label, key in zip("JT", keys))
        specs.append((title, groups))
    panels = decode(files["summary-points.json"])
    assert len(panels) == 4 and files["summary-points.json"] == pretty(panels)
    for i, (p, (title, groups)) in enumerate(zip(panels, specs)):
        assert set(p) == {"title", "series", "bounds", "xlim", "ylim"} and p["title"] == title
        left, bottom, right, top = p["bounds"]
        assert 0 <= left < right <= 1 and 0 <= bottom < top <= 1
        x0, x1 = p["xlim"]
        y0, y1 = p["ylim"]
        end = 12 if i < 2 else 7
        margin = (end - 3) * .055
        assert [x0, x1] == [3 - margin, end + margin] and y0 < y1
        expected = []
        for label, key, selected in groups:
            pts = [[int(r["N"]), float(r[key])] for r in selected if r[key]]
            blank = [int(r["N"]) for r in selected if not r[key]]
            assert all(x0 < x < x1 and y0 < y < y1 for x, y in pts)
            expected.append(dict(series=label, points=pts, missing=blank))
        assert canonical(p["series"]) == canonical(expected)
    png, pdf = files["summary.png"], files["summary.pdf"]
    assert png.startswith(b"\x89PNG\r\n\x1a\n") and png.endswith(b"\0\0\0\0IEND\xaeB`\x82")
    assert pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF")


def main():
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError
    assert Path(__file__).resolve(strict=True) == ROOT / HERE / "verify_complete.py"
    assert sys.argv[1:] in (["complete1"], ["complete2"])
    ticket = sys.argv[1]
    folder = Path("scratch/so3_deep") / ticket
    path = HERE / (ticket + ".json")
    receipt = read(path)
    rec = decode(receipt)
    assert receipt == pretty(rec)
    wanted = {MAIN, EXTRA, DIP, CODE, TRIAL, RAW, "diagnostics.csv", "DeltaS-all.csv",
              "summary.png", "summary.pdf", "summary-points.json", "README.md"}
    outer = read(folder / TITLE)
    m, files = unpack(outer, wanted, (ticket, TITLE, rec))
    assert set(m["files"]) == wanted
    assert {p.name for p in folder.iterdir()} == wanted | {TITLE, "sources.json"}
    assert read(folder / "sources.json") == pretty(m)
    assert all(read(folder / k) == v for k, v in files.items())
    refs = inputs(m["sources"], path, receipt)
    groups, contents = [], {}
    for name, tag, key, members in (
        (MAIN, "study1", "study/study1.json", {CODE, "DeltaS.csv"}),
        (EXTRA, "filtered1", "filtered/filtered1.json", {"original.csv", "dimensions.csv", "raw/fsverify.json"}),
        (DIP, "tower1", "tower/tower1.json", {"diagnostics.csv"}),
        (CODE, "release2", "release2.json", None),
        (TRIAL, "release3", "filtered/release3.json", None)):
        proof = refs[key]
        assert proof["ticket"] == tag
        digest = sha(files[name])
        if members is not None:
            assert digest == proof["sha256"]
            _, contents[name] = unpack(files[name], members, (tag, name, proof))
        else:
            assert digest == proof["archive"]
            assert proof["version"] == ("2.0.0" if name == CODE else "1.0.1")
        groups.append(dict(archive=name, ticket=tag, sha256=digest))
    assert contents[MAIN][CODE] == files[CODE]
    assert contents[DIP]["diagnostics.csv"] == files["diagnostics.csv"]
    groups.append(smoke(files, refs, m["sources"], contents[EXTRA]["raw/fsverify.json"]))
    assert canonical(m["groups"]) == canonical(groups)
    rows = joined(files, contents[MAIN], contents[EXTRA])
    report(files, rows, refs["study/complete.py"])
    figures(files, rows)


if __name__ == "__main__":
    try:
        warnings.simplefilter("error")
        main()
    except BaseException as exc:
        tb, line = exc.__traceback__, 0
        while tb:
            if tb.tb_frame.f_globals is globals():
                line = tb.tb_lineno
            tb = tb.tb_next
        print(type(exc).__name__, line)
        raise SystemExit(1) from None
    print("PASS archives=7 files=13 smoke_rows=20 joined_rows=11 report_rows=15 panels=4")
