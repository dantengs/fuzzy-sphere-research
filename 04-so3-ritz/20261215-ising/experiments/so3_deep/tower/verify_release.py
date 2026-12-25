"""Blind tower1 release verification. Static review only, not executed.
Trust anchors are the approved local reviews and publication receipts.
The sealed vector archives are authenticated through their approved proofs.
"""
import csv, importlib.util, io, json, math, re, sys, warnings, zipfile
from functools import cache
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
E, W, V = "experiments/so3_deep/", "experiments/so3_mc/", "so3_deep/validation/"
T, F, N = E+"tower/", E+"filtered/", W+"n12/"
BASE = "530e0501015da220fef767360a6c44584986b151"
STAGES = (("ds3", "fs_check3", [3, 4], 2),
          ("dm1", "fm_check1", [5, 6], 4),
          ("dl1", "fl_check1", [7], 10))
HEX = re.compile("[0-9a-f]{64}")
HEAD = ("N verified_low_modes flags extra_flags s j t DeltaS_J DeltaS_T "
        "connected_norm weight m_N m_check R f_point f_area f_volume "
        "amplitude_ok slope_point slope_area slope_volume norm_x norm_y "
        "vacuum_ratio a b dipole_ok eta_J epsilon_J commutator_J "
        "eta_T epsilon_T commutator_T").split()


@cache
def read(name):
    p = ROOT/name
    assert p.resolve(strict=True) == p and p.is_file() and ROOT in p.parents
    return p.read_bytes()


def digest(b):
    return sha256(b).hexdigest()


def canonical(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def decode(b):
    def unique(pairs):
        obj = dict(pairs)
        assert len(obj) == len(pairs)
        return obj
    obj = json.loads(b, object_pairs_hook=unique)
    canonical(obj)
    return obj


def equal(a, b):
    assert canonical(a) == canonical(b)


def pins(paths):
    return {p: digest(read(p)) for p in paths}


def names(prefix, words):
    return {prefix+k for k in words.split()}


def publication(folder, ticket, title, wanted):
    dest = "scratch/so3_"+ticket[:-1]+"/"+ticket+"/"
    receipt = decode(read(folder+ticket+".json"))
    raw = read(dest+title)
    assert digest(raw) == receipt["sha256"]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        manifest = z.read("sources.json")
        meta = decode(manifest)
        assert set(meta) == {"schema", "groups", "sources", "files"}
        assert meta["schema"] == "so3-publication/2"
        keys = set(meta["files"])
        assert "sources.json" not in keys and wanted <= keys
        assert z.namelist() == sorted(keys | {"sources.json"}) and not z.comment
        assert all(HEX.fullmatch(v) for v in (*meta["sources"].values(), *meta["files"].values()))
        for e in z.infolist():
            assert e.orig_filename == e.filename and e.create_system == 3 and not e.flag_bits
            assert e.compress_type == zipfile.ZIP_DEFLATED and e.external_attr >> 16 == 0o100644
        equal(receipt, dict(schema="so3-publication-receipt/2", ticket=ticket, archive=title,
                            sha256=digest(raw), sources=digest(manifest), count=len(keys)+1))
        data = {k: z.read(k) for k in wanted}
        assert all(digest(b) == meta["files"][k] for k, b in data.items())
        if folder == T:
            assert keys == wanted and manifest == read(dest+"sources.json")
            assert all(b == read(dest+k) for k, b in data.items())
    return meta, data


def approval(folder, tag, ns):
    path = folder+"proofs/"+tag+".json"
    review = folder+"reviews/"+tag
    proof, gate = decode(read(path)), decode(read(review+".json"))
    assert proof["stage"] == gate["stage"] == tag
    assert proof["verified"] is gate["cleared"] is True
    assert gate["proof"] == digest(read(path)) and read(review+".md").strip()
    assert gate["review_sha256"] == digest(read(review+".md"))
    paths = {path, review+".json", review+".md"}
    if folder == F:
        order = F+"proofs/ordered_"+tag+".json"
        assert digest(read(order)) == gate["ordered"]
        equal(decode(read(order)), dict(stage=tag, sizes=ns, ordered_replay=True,
                                         sources=pins({path, F+"check_order.py"})))
        paths.add(order)
    return proof, paths


def record(folder, tag, expected):
    path = folder+"records/"+tag+".json"
    assert digest(read(path)) == expected
    r = decode(read(path))
    assert r["stage"] == tag and r["cluster"] == "ResearchCluster"
    assert r["directory"].endswith("/"+tag) and re.fullmatch("[0-9a-f]{40}", r["commit"])
    assert all(HEX.fullmatch(r[k]) for k in ("archive", "source_tar", "manifest"))
    return r, path


def evidence():
    notes = names("reviews/", "matrixphysics.md physics.md ds1_pre.md ds2_pre.md ds3_pre.md")
    wanted = notes | {"README.md", "plan.md", "diagnostics.csv"}
    wanted |= {"raw/"+s+".json" for s, _, _, _ in STAGES}
    tm, files = publication(T, "tower1", "Dipole-results.zip", wanted)
    fm, inputs = publication(F, "filtered1", "Filtered-results.zip",
                             {"raw/"+s[:2]+"verify.json" for _, s, _, _ in STAGES})
    assert all(files[k] == read(T+k) for k in notes | {"plan.md"})
    plan = {s: dict(label=s+"probe", source=f, mem_gib=m) for s, f, _, m in STAGES}
    equal(decode(read(T+"plan.json")), dict(schema="tower-jobs/1", stages=plan))
    core = names(T, "plan.md plan.json dipole.py campaign.py proof.py bundle.py moments.py")
    sources = core | {T+"publish_tower.py", E+"artifacts.py"} | {T+k for k in notes}
    sources |= names(F, "verify_release.py filtered1.json reviews/verified-filtered1.md")
    sup = {W+"blind.py", N+"engine.py", N+"batch.sh"}
    fixed = pins(core | sup | names(F, "plan.md plan.json proof.py check_order.py")
                 | names(V, "neutral.py independent.py") | names(N, "bundle.py dispatch.py")
                 | {W+"scale/run.py", "experiments/so3_ritz_v1/lifecycle.py"})
    groups, upstream, pairs, prior, seen = {}, [], [], set(), set()
    for stage, tag, ns, mem in STAGES:
        p, paths = approval(T, stage, ns)
        u, extra = approval(F, tag, ns)
        assert pins(extra).items() <= fm["sources"].items()
        equal(p["fixed"], fixed)
        assert all(u["sources"][V+k] == fixed[V+k] for k in ("neutral.py", "independent.py"))
        label, prefix = stage+"probe", tag[:2]
        key, primary = prefix+"verify", tag.replace("_check", "")
        r, rp = record(T, stage, p["record"])
        src, sp = record(F, primary, u["records"][primary])
        paths.add(rp)
        sources.update(paths)
        assert set(r["jobs"]) == {label} and p["job"] == label
        equal(p["sizes"], ns)
        job, meta = r["jobs"][label], p["meta"]
        assert type(job["id"]) is int and job["id"] > 0 and job["id"] not in seen
        seen.add(job["id"])
        assert (job["state"], job["exit_code"], job["partition"], job["cpus_per_task"]) == (
            "COMPLETED", "0:0", "normal", "1")
        assert HEX.fullmatch(job["freeze"]) and job["receipt"] == meta["receipt"]
        assert set(meta) == {"sha256", "receipt", "runtime", "peak_kib", "cpu_seconds"}
        assert all(HEX.fullmatch(meta[k]) for k in ("sha256", "receipt", "runtime"))
        assert 0 < meta["peak_kib"] <= mem*1024**2 and 0 <= meta["cpu_seconds"] < 960
        raw = files["raw/"+stage+".json"]
        assert digest(raw) == meta["sha256"]
        groups[stage] = dict(job=label, sizes=ns, sha256=digest(raw))
        audit = inputs["raw/"+key+".json"]
        assert digest(audit) == u["jobs"][key]["sha256"]
        a, d = decode(audit), decode(raw)
        assert a["verified"] is True and a["schema"] == "so3-control-audit/1"
        assert set(a) == set("schema verified inputs sizes checks calibration assessments".split())
        equal(a["checks"], ("basis clusters connected dipole full_residual labels nested neutral "
                            "quadrupoles ratio replay replica termination").split())
        equal(a["sizes"], ns)
        actual = {prefix+k+str(n) for n in ns for k in "tr"}
        equal(a["inputs"], {k: u["jobs"][k]["sha256"] for k in actual})
        assert digest(canonical(a["assessments"])) == a["calibration"] == u["calibration"]
        upstream.append(dict(stage=tag, sizes=ns, raw=key, calibration=a["calibration"]))
        cases, links = {}, {}
        for n in ns:
            k = prefix+"t"+str(n)
            j = src["jobs"][k]
            assert j["state"] == "COMPLETED" and j["exit_code"] == "0:0"
            assert j["receipt"] == u["jobs"][k]["receipt"] and HEX.fullmatch(a["inputs"][k])
            cases[k] = dict(n=n, sha256=a["inputs"][k])
            links[k] = dict(root=src["directory"], label=k, receipt=j["receipt"], slurm=str(j["id"]),
                            node=j["node"], freeze=j["freeze"], manifest=src["manifest"], commit=src["commit"])
        case = dict(job=label, sources=cases)
        equal(d, dict(schema="so3-dipole/1", verified=True, cases=case, rows=d["rows"]))
        for rows in (d["rows"], a["assessments"]):
            equal([x["n"] for x in rows], ns)
        pairs.extend(zip(d["rows"], a["assessments"]))
        py = {N+Path(k).name: fixed[k] for k in (T+"dipole.py", V+"neutral.py", V+"independent.py")}
        py[N+"cases.json"] = digest(canonical(case)+b"\n")
        task = dict(entry="dipole", scope="control_review", reference=True, interface="multi",
                    files=py, inputs=links, expect=["audit.json"], mem_gib=mem, minutes=15, nodes=None)
        manifest = dict(format="so3-cluster/1", stage=stage, commit=r["commit"], base=BASE,
                        jobs={label: task}, supervisor=pins(sup), git=fixed | pins(extra | {sp} | prior))
        assert digest(canonical(manifest)+b"\n") == r["manifest"]
        prior = paths
    equal(tm["groups"], groups)
    equal(tm["sources"], pins(sources))
    equal(fm["groups"], upstream)
    assert [x["n"] for x, _ in pairs] == list(range(3, 8))
    return pairs, files, fixed[T+"moments.py"]


def checker(pin):
    path = ROOT/T/"moments.py"
    raw = read(T+"moments.py")
    assert HEX.fullmatch(pin) and digest(raw) == pin
    spec = importlib.util.spec_from_file_location("_approved_tower_moments", path)
    mod = importlib.util.module_from_spec(spec)
    exec(compile(raw, str(path), "exec", dont_inherit=True), vars(mod))
    return mod.validate_moments


def row(item, a, prev, validate):
    n, flags = a["n"], a["flags"]
    assert type(flags) is list and all(type(k) is str and k and "|" not in k for k in flags)
    ok = not flags
    assert a["verified_low_modes"] is ok
    trial = dict(n=n, dim=a["basis"], paths=a["trial_paths"], connected=a["connected"])
    validate(item, trial)
    roots = {k: trial["paths"][k][-1]["roots"] for k in "SJT"}
    e0, es = roots["S"][:2]
    s, j, t = es-e0, roots["J"][0]-e0, roots["T"][0]-e0
    ds = [2*s/j if j > 0 else None, 3*s/t if t > 0 else None]
    last = a["path"][-1]
    equal([last[k] for k in ("depth", "vacuum", "s", "j", "t", "DS_J", "DS_T")],
          [64, e0, s, j, t, *ds])
    p, q = item["positive"], item["density"]
    extra = set(item["flags"])
    amp = {"AMPLITUDE_MISSING", "AMPLITUDE_SENSITIVE", "t_SENSITIVE"}
    shared = {"0_LABEL", "S_LABEL", "0_RESIDUAL", "S_RESIDUAL"}
    valid, ready = ok and not (extra & (amp | shared)), ok and extra <= amp
    m, other = p["amplitude"], q["amplitude"]
    assert ("AMPLITUDE_MISSING" in extra) == (min(m, other) <= 1e-12)
    assert ("DIPOLE_MISSING" in extra) == (min(z["length"]["x"] for z in (p, q)) <= 1e-12)
    for side in (p, q):
        x, y = side["length"]["x"], side["length"]["y"]
        response = side["response"]
        assert (response is None) == (x <= 1e-12)
        if response is not None:
            assert response["vacuum_ratio"] == y/x
            for k, omega in (("J", j/2), ("T", t/3)):
                unit = response[k]
                assert (unit is None) == (omega <= 0)
                if unit is not None:
                    assert unit["omega"] == omega
                    lhs = (2*omega*unit["eta"])**2
                    rhs = (response["mean"]-omega)**2+response["width"]**2
                    assert math.isclose(lhs, rhs, rel_tol=1e-9, abs_tol=1e-9)
    radius = math.sqrt((n-1)/2)
    area = 4*math.pi*((n-1)/2)
    fields = [m*n*n/(area*area*(2*n-1)), m/area, m/n]
    assert math.isclose(fields[0], m*(n/area)**2/(2*n-1), rel_tol=1e-14)
    slopes = [None]*3
    if prev is not None:
        assert prev["N"] == n-1
        if valid and prev["amplitude_ok"]:
            for i, key in enumerate(("f_point", "f_area", "f_volume")):
                old = prev[key]
                assert min(fields[i], old) > 0
                ratio = radius/prev["R"] if i < 2 else math.sqrt(n/(n-1))
                slopes[i] = -math.log(fields[i]/old)/math.log(ratio)
                independent = 2*(math.log(old)-math.log(fields[i]))/math.log1p(1/(n-2 if i < 2 else n-1))
                assert math.isclose(slopes[i], independent, rel_tol=1e-12, abs_tol=1e-12)
    r = p["response"] or {}
    units = [(r.get(k) or {}).get(v) for k in "JT" for v in ("eta", "epsilon", "commutator")]
    values = [n, ok, "|".join(flags), "|".join(item["flags"]), s, j, t, *ds,
              p["norm"], p["weight"], m, other, radius, *fields, valid, *slopes,
              p["length"]["x"], p["length"]["y"], r.get("vacuum_ratio"),
              r.get("mean"), r.get("width"), ready, *units]
    assert len(values) == len(HEAD) and all(math.isfinite(x) for x in values if type(x) is float)
    return dict(zip(HEAD, values))


def tables(files, rows):
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(HEAD)
    writer.writerows([[r[k] for k in HEAD] for r in rows])
    assert stream.getvalue().encode("utf-8-sig") == files["diagnostics.csv"]
    text = files["README.md"].decode("utf-8")
    expected = []
    for header, marks, fields in (
        ("N 低态 偶极数值 J_定标 T_定标 真空比 a b ηⱼ ηₜ εⱼ εₜ", "verified_low_modes dipole_ok",
         "DeltaS_J DeltaS_T vacuum_ratio a b eta_J eta_T epsilon_J epsilon_T"),
        ("N 跃迁数值 谱权重 m_N 点值 点值斜率 固定离散耦合 轨道体积", "amplitude_ok",
         "weight m_N f_point slope_point slope_area slope_volume")):
        labels = [k.replace("_定标", " 定标") for k in header.split()]
        matrix = [labels, ["---:"]*len(labels)]
        for r in rows:
            cells = [str(r["N"])] + ["通过" if r[k] else "保留" for k in marks.split()]
            cells += ["—" if r[k] is None else format(float(r[k]), ".7g") for k in fields.split()]
            assert len(cells) == len(labels)
            matrix.append(cells)
        lines = ["| "+" | ".join(cells)+" |" for cells in matrix]
        assert "\n\n"+"\n".join(lines)+"\n\n" in text
        expected.extend(lines)
    assert [line for line in text.splitlines() if "|" in line] == expected


try:
    warnings.simplefilter("error")
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError
    assert sys.argv[1:] == ["tower1"] and Path.cwd() == ROOT
    assert Path(__file__).resolve(strict=True) == ROOT/T/"verify_release.py"
    pairs, files, pin = evidence()
    validate = checker(pin)
    rows = []
    for item, assessment in pairs:
        rows.append(row(item, assessment, rows[-1] if rows else None, validate))
    assert len(rows) == 5
    tables(files, rows)
except BaseException as exc:
    tb, line = exc.__traceback__, 0
    while tb:
        if tb.tb_frame.f_globals is globals():
            line = tb.tb_lineno
        tb = tb.tb_next
    print(type(exc).__name__, line)
    sys.exit(1)
print("PASS archives=2 stages=3 audits=3 sizes=5 implementations=10 csv=1 tables=2")
