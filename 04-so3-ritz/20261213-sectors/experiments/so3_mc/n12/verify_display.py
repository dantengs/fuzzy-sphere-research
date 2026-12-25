"""Offline N12 display audit. Run with python -I -B verify_display.py DIRECTORY."""
import os
import sys

OUT = os.dup(1)
with open(os.devnull, "wb") as sink:
    os.dup2(sink.fileno(), 1)
    os.dup2(sink.fileno(), 2)

stage = "ENVIRONMENT"


def require(condition):
    if not condition:
        raise ValueError()


try:
    import csv
    import hashlib
    import html
    import io
    import itertools
    import json
    import math
    import re
    import stat
    import xml.etree.ElementTree as ET
    from pathlib import Path

    require(sys.flags.isolated and sys.dont_write_bytecode)
    require(__debug__ and sys.version_info[:3] == (3, 14, 6))
    require(len(sys.argv) == 2)

    stage = "PDF_BACKEND"
    try:
        import pymupdf as fitz
    except ImportError:
        import fitz
    require(hasattr(fitz, "Pixmap") and hasattr(fitz, "open"))

    JOBS = ("af04a", "af04b", "af02a", "af02b")
    RUNS = ("dmain", "drep")
    CHANNELS = ("vac", "J", "phi")
    TIMES = (0.08, 0.16, 0.24, 0.32)
    ORDER = ("vac2", "J2", "phi2", "S2", "T1", "vac1", "J1", "phi1")
    NAMES = {"vac": "真空", "J": "J", "phi": "φ"}
    DN = ("真空能量 · 2 列", "J · 2 列", "φ · 2 列", "S · 2 列",
          "T · 1 列", "真空能量 · 1 列", "J · 1 列", "φ · 1 列")
    STATUS = {
        "replicated_nonzero_short_time_slope": "两步长均重复检出非零斜率",
        "unreportable": "部分端点未达标，无法联合判断",
        "not_resolved": "未通过联合检出判据",
    }
    STATE = {"MISSING": "缺少所需的根", "UNRESOLVED": "未通过联合检查",
             "TRIAL_ONLY": "仅在试探空间内通过"}
    AF = dict(
        NONPOSITIVE="实部非正", ZERO_MODULUS="零模长",
        IMAGINARY="虚部过大", CONCENTRATION="群贡献过于集中",
        LOW_SIGNAL="端点信噪比不足", ZERO_SE="标准误为零",
        LARGE_JACK_BIAS="删群偏差超限", INCLUDES_ZERO="区间含零",
        PAIR_DISAGREEMENT="两次估计差异超限", NO_COMMON_SIGN="符号不一致")
    DIRECT = dict(
        INFLUENCE="个别群影响大", BIAS="删群偏差超限",
        NO_MASS="权重为零", CONCENTRATION="贡献集中",
        SIGN_OR_SNR="符号或信噪比不足",
        INSERTION_IDENTITY="插入恒等式不一致", RANK_LOSS="秩不足",
        NONPOSITIVE_METRIC_DIAGONAL="度量对角元非正",
        NEGATIVE_RESIDUAL2="残差平方估计为负", MISSING="缺根",
        NONPOSITIVE_GAP="估计差值非正", GAP_SNR="差值信噪比不足",
        NO_STOCHASTIC_VARIATION="未测出随机涨落",
        UNRESOLVED="单次未通过", SAMPLED_CONCENTRATION="抽样权重集中",
        NO_SAMPLED_MASS="抽样未见贡献",
        SAMPLED_MASS_LOST_ON_DELETION="删群后抽样贡献消失",
        IDENTICAL_SIGNED_DELETIONS="带符号矩删群无变化",
        NO_EMPIRICAL_DELETE_SPREAD="删群未测出波动",
        REPLICA_DISCREPANCY="独立重复差异超限",
        CORE_DISCREPANCY="确定性部分不一致")

    def sha(b):
        return hashlib.sha256(b).hexdigest()

    def canonical(x):
        return json.dumps(x, sort_keys=True, allow_nan=False).encode()

    def digest(x):
        return sha(canonical(x))

    def hex64(x):
        return isinstance(x, str) and bool(re.fullmatch("[0-9a-f]{64}", x))

    def unique(pairs):
        result = dict(pairs)
        require(len(result) == len(pairs))
        return result

    def decode(b):
        result = json.loads(b, object_pairs_hook=unique,
                            parse_constant=lambda x: require(False))
        canonical(result)
        return result

    def num(x):
        require(type(x) in (int, float) and math.isfinite(x))
        return x

    def close(x, y):
        return math.isclose(num(x), num(y), rel_tol=2e-13, abs_tol=1e-14)

    def group(k):
        return "0." + k[2:4] + " / " + k[-1].upper()

    def fmt(x):
        if x is None:
            return "—"
        return format(num(x), ".5g") if x else "0"

    def measure(s):
        return "—" if s is None else fmt(s["value"]) + " ± " + fmt(s["se"])

    def triple(s):
        if s is None:
            return [""] * 3
        v = [num(s[k]) for k in ("value", "se", "jack_bias")]
        require(v[1] >= 0)
        return v

    def af_flags(p):
        return "、".join(AF[k] for k in p["flags"]) or "无"

    def flags(p):
        f = p["flags"]
        require(type(f) is list and len(f) == len(set(f)))
        require(all(type(x) is str for x in f))
        return "|".join(f)

    stage = "FILE_CONTRACT"
    root = Path(sys.argv[1]).absolute()
    require(".." not in root.parts and not str(root).startswith("\\\\"))
    require(root.is_dir() and root.resolve() == root)

    def read(name):
        p = root / name
        s = p.lstat()
        require(stat.S_ISREG(s.st_mode) and not p.is_symlink())
        require(not getattr(s, "st_file_attributes", 0) & 1024)
        require(p.resolve().parent == root)
        require(0 < s.st_size <= 100_000_000)
        b = p.read_bytes()
        require(len(b) == s.st_size)
        return b

    core = ("signals.json", "index.html", "slopes.csv", "amplitudes.csv",
            "variational.csv", "overview.png", "amplitudes.png",
            "variational.png", "signals.pdf", "screens.csv", "residuals.csv")
    data = {n: read(n) for n in ("checksums.json",) + core}
    manifest = decode(data["checksums.json"])
    synthetic = manifest["fixture"]
    require(type(synthetic) is bool)
    require(set(manifest["files"]) == (set(core) if synthetic else set(core) | {"provenance.json"}))
    require(all(sha(data[n]) == manifest["files"][n] for n in core))
    require(isinstance(manifest["playwright"], str))

    strict_cases = {
        "38a63bb3779a37ef6f2d9683151db29c8659d788db9b0724ba5653efccb69727",
        "1269fa0cc2a8cd3e56922a82adb768fceb6d8c6d6fac587c5314d6fc7b9f312b"}
    if synthetic:
        require(sha(data["signals.json"]) in strict_cases | {
            "ee86519881cb2ad71d02327bbfe64e5beec70e68c735291374abf4807485997b",
            "65c8cde93f5165d43a9b88cca057d7557de9f8e34cede325570bc2ec313972bc"})
    else:
        data["provenance.json"] = read("provenance.json")
        if "provenance.json" in manifest["files"]:
            require(sha(data["provenance.json"]) ==
                    manifest["files"]["provenance.json"])

    obj = decode(data["signals.json"])
    require(set(obj) == ({"af", "direct", "synthetic"} if synthetic
                         else {"af", "direct"}))
    require(obj.get("synthetic", False) is synthetic)
    af, direct = obj["af"], obj["direct"]
    origin = "SYNTHETIC_NO_PHYSICS" if synthetic else "N12_G1_PILOT"
    marker = ("合成排版测试 · 无物理数据" if synthetic
              else "小统计量试算 · 仅供判断信号")

    stage = "PROVENANCE"
    proof = {}
    if not synthetic:
        proof = decode(data["provenance.json"])
        require(set(proof) == {"af", "direct"})
        receipts = []
        for name, labels in (("af", JOBS), ("direct", RUNS)):
            p = proof[name]
            require(set(p) == {"terminal_stage", "receipt", "inputs",
                               "full_summary_sha256", "display_sha256"})
            require(p["terminal_stage"] == name + "_join1")
            expected = set(labels) | {"proof_" + x for x in labels}
            require(set(p["inputs"]) == expected)
            require(p["display_sha256"] == digest(obj[name]))
            require(hex64(p["full_summary_sha256"]))
            if name == "af":
                require(p["full_summary_sha256"] == p["display_sha256"])
            receipts.extend([p["receipt"], *p["inputs"].values()])
        require(all(map(hex64, receipts)))
        require(len(receipts) == len(set(receipts)))

    strict = not synthetic or sha(data["signals.json"]) in strict_cases
    stage = "SUMMARY_CONTRACT"
    require(set(af) == {"runs", "decisions"})
    require(set(af["runs"]) == set(JOBS))
    require(set(af["decisions"]) == {"J", "phi"})
    require(direct["primary"] == list(ORDER[:5]))
    require(set(direct["estimates"]) == set(ORDER))

    if strict:
        require(direct["schema"] == "so3-direct/1")
        require(direct["scope"] == "independent_stream_comparison")
        require(direct["interpretation"] == "fixed_trial_subspaces_only")
        require(direct["pooled"] is False)
        require(direct["seeds"] == {"dmain": 4122127301, "drep": 4122127302})
        require(set(direct["raw_sha256"]) == set(RUNS))
        require(len(set(direct["raw_sha256"].values())) == 2)
        require(set(direct["sources"]) == {"direct.py", "direct.json", "states.py"})
        require(all(map(hex64, direct["raw_sha256"].values())))
        require(all(map(hex64, direct["sources"].values())))

    def critical(t):
        # Independent integration of the df=63 Student density.
        angle = math.atan(num(t) / math.sqrt(63))
        u, v = angle, math.pi / 2
        for k in range(2, 63, 2):
            u = ((k - 1) * u + math.sin(angle) * math.cos(angle)**(k - 1)) / k
            v *= (k - 1) / k
        require(abs(u / v - (1 - .05 / 8)) < 1e-10)

    def endpoint(p):
        a, z = p["amplitude"], p["sign"]
        triple(a)
        triple(z)
        flags(p)
        if not strict:
            return
        f = []
        if a["value"] <= 0:
            require("NONPOSITIVE" in p["flags"])
        # Nonpositive deletion values cannot be reconstructed here.
        if "NONPOSITIVE" in p["flags"]:
            f.append("NONPOSITIVE")
        im = p["max_relative_imag"]
        if im is None:
            f.append("ZERO_MODULUS")
        else:
            require(z is not None and num(im) >= 0)
            if im > 1e-8:
                f.append("IMAGINARY")
        ess, share = p["effective_groups"], p["max_share"]
        require((ess is None) == (share is None))
        if ess is not None:
            require(0 < num(ess) <= 64 + 1e-10 and 0 < num(share) <= 1)
            if ess < 32 or share > .1:
                f.append("CONCENTRATION")
        else:
            require(im is None and z is None)
        if any(x is None or x["value"] < 5 * x["se"] for x in (a, z)):
            f.append("LOW_SIGNAL")
        require(0 <= num(p["negative_fraction"]) <= 1)
        require(num(p["max_modulus"]) >= 0)
        require(p["flags"] == f)

    slopes, amps, vari = [], [], []
    tables = [[], [], [], [], []]

    def window(k, i):
        return af["runs"][k]["windows"][i]

    for k in JOBS:
        run = af["runs"][k]
        t = num(run["critical_t"])
        require(t > 0 and len(run["windows"]) == 4)
        if strict:
            critical(t)
        prev = None
        for i, right in enumerate(TIMES):
            w = window(k, i)
            left = TIMES[i-1] if i else 0.
            require((w["left"], w["right"]) == (left, right))
            require(w["primary"] is (i == 0))
            require(set(w["points"]) == set(CHANNELS))
            require(set(w["slopes"]) == {"J", "phi"})
            if strict:
                require(1 <= w["min_families"] <= 96)
                require(0 <= num(w["max_metric_error"]) <= 1e-8)

            for c in CHANNELS:
                p = w["points"][c]
                endpoint(p)
                a, z = p["amplitude"], p["sign"]
                amps.append([origin, k, c, right, *triple(a), *triple(z),
                             p["effective_groups"], p["max_share"], flags(p)])
                tables[1].append([group(k), NAMES[c], fmt(right), measure(a),
                                  measure(z), fmt(p["effective_groups"]),
                                  fmt(p["max_share"]), af_flags(p)])

            for c in ("J", "phi"):
                p = w["slopes"][c]
                s = p["estimate"]
                pair = p.get("interval")
                require(("interval" in p) == (i == 0 and s is not None))
                f = sorted({q for x in (prev, w) if x is not None
                            for name in ("vac", c)
                            for q in x["points"][name]["flags"]})
                if strict:
                    require((s is None) == bool(f))
                if s is not None:
                    value, se, bias = triple(s)
                    if se <= 0:
                        f.append("ZERO_SE")
                    if abs(bias) > .5 * se:
                        f.append("LARGE_JACK_BIAS")
                    if not i:
                        require(len(pair) == 2)
                        require(close(pair[0], value - t * se))
                        require(close(pair[1], value + t * se))
                        if abs(value) <= t * se:
                            f.append("INCLUDES_ZERO")
                else:
                    require(p["flags"])
                if strict:
                    require(p["flags"] == f)
                slopes.append([origin, k, c, w["left"], right, int(i == 0),
                               *triple(s), *(pair or ["", ""]), flags(p)])
                tables[0].append([
                    group(k), NAMES[c], f"{left:.2f}–{right:.2f}", measure(s),
                    fmt(s["jack_bias"]) if s else "—",
                    " / ".join(map(fmt, pair)) if pair else "—", af_flags(p)])
            prev = w

    for c in ("J", "phi"):
        d = af["decisions"][c]
        rows = {k: window(k, 0)["slopes"][c] for k in JOBS}
        missing = any(p["estimate"] is None for p in rows.values())
        expected = [] if missing else list(itertools.combinations(JOBS, 2))
        require([(p["a"], p["b"]) for p in d["pairs"]] == expected)
        f = {q for p in rows.values() for q in p["flags"]}
        for p in d["pairs"]:
            a, b = p["a"], p["b"]
            x, y = rows[a]["estimate"], rows[b]["estimate"]
            diff = x["value"] - y["value"]
            err = math.hypot(x["se"], y["se"])
            if strict:
                require(close(p["difference"], diff) and close(p["se"], err))
            if abs(diff) > 3 * err:
                f.add("PAIR_DISAGREEMENT")
            if x["value"] * y["value"] <= 0:
                f.add("NO_COMMON_SIGN")
            tables[2].append([NAMES[c], group(a), group(b),
                              fmt(p["difference"]), fmt(p["se"])])
        if strict:
            require(d["flags"] == sorted(f))
        require(d["status"] == ("unreportable" if missing else
                "not_resolved" if d["flags"] else
                "replicated_nonzero_short_time_slope"))
        flags(d)

    def check_direct(k, item, sampled):
        source = "vac2" if k == "S2" else k
        base = None if k.startswith("vac") else "vac" + k[-1]
        kind = ("ordered_scalar_ritz_separation" if k == "S2" else
                "energy" if base is None else "trial_gap")
        require(item["primary"] is sampled and item["kind"] == kind)
        f = set()
        missing = False
        for r in RUNS:
            p = item[r]
            require("delete" not in p)
            require(p["primary"] is sampled and p["sampled"] is sampled)
            require(p["source"] == source and p["root"] == int(k == "S2"))
            require(p["vacuum"] == base and p["kind"] == kind)
            require(p["replication_checked"] is False)
            require(p["flags"] == sorted(set(p["flags"])))
            f.update(r + "/" + q for q in p["flags"])
            if p["status"] == "MISSING":
                missing = True
                require(any(q.endswith("/MISSING") for q in p["flags"]))
                require(not {"value", "se", "jack_bias"}.intersection(p))
                continue
            value, se, bias = triple(p)
            require(p["status"] == ("UNRESOLVED" if p["flags"] else "TRIAL_ONLY"))
            require(0 <= p["group"] < 64 and num(p["max_delete"]) >= 0)
            tol = 1e-10 * max(1., abs(value))
            tests = {
                "NONPOSITIVE_GAP": base is not None and value <= 0,
                "GAP_SNR": base is not None and value <= 5 * se,
                "NO_STOCHASTIC_VARIATION": sampled and se == 0,
                "estimate/BIAS": abs(bias) > .5 * se + tol,
                "estimate/INFLUENCE": p["max_delete"] > .5 * se + tol,
            }
            for q, needed in tests.items():
                require((q in p["flags"]) == needed)
            if not sampled:
                require(se == bias == p["max_delete"] == 0)

        require(item["replication_checked"] is (not missing))
        if missing:
            f.update(r + "/UNRESOLVED" for r in RUNS if item[r]["status"] == "UNRESOLVED")
            f.add("MISSING")
            require(item["stochastic_replication"] is False)
            require(not {"difference", "combined_se", "limit"}.intersection(item))
            status = "MISSING"
        else:
            for r in RUNS:
                if item[r]["status"] == "UNRESOLVED":
                    f.add(r + "/UNRESOLVED")
            a, b = (item[r] for r in RUNS)
            delta = a["value"] - b["value"]
            se = math.hypot(a["se"], b["se"])
            tol = 1e-10 * max(1., abs(a["value"]), abs(b["value"]))
            limit = tol + (4 * se if sampled else 0)
            for key, value in (("difference", delta), ("combined_se", se),
                               ("roundoff", tol), ("limit", limit)):
                require(close(item[key], value))
            if se:
                require(close(item["discrepancy_se"], abs(delta) / se))
            else:
                require(item["discrepancy_se"] is None)
            evidence = sampled and a["se"] > 0 and b["se"] > 0
            require(item["stochastic_replication"] is evidence)
            if sampled and not evidence:
                f.add("NO_STOCHASTIC_VARIATION")
            if abs(delta) > limit:
                f.add("REPLICA_DISCREPANCY" if sampled else "CORE_DISCREPANCY")
            status = "UNRESOLVED" if f else "TRIAL_ONLY"
        require(item["flags"] == sorted(f) and item["status"] == status)
        roots = [[source,int(k == "S2")]] + ([] if base is None else [[base,0]])
        require(item["required_roots"] == roots)
        additions = []
        for r in RUNS:
            p = item[r]
            extra = direct["diagnostics"][r]["flags_by_estimate"][k]
            require(p["supplemental_flags"] == extra)
            require(sorted(q.split("/",1)[1].rsplit("/",1)[0] for q in p["flags"]
                           if q.startswith("supplemental/")) == sorted(extra))
            additions.extend(r+"/"+q for q in extra)
            prior = p["original_status"]
            require(prior in STATE)
            require(p["status"] == ("UNRESOLVED" if extra and prior=="TRIAL_ONLY" else prior))
        prior = item["original_status"]
        require(prior in STATE and item["supplemental_flags"] == sorted(set(additions)))
        require(status == ("UNRESOLVED" if additions and prior=="TRIAL_ONLY" else prior))
        replicated = item["stochastic_replication"]
        require(item["evidence"] == dict(
            comparison_performed=not missing, nonconstant_independent_spread=replicated,
            within_replica_limit=None if missing else abs(item["difference"]) <= item["limit"],
            supplemental_pass=not additions, screened_stochastic_replication=replicated and status == "TRIAL_ONLY",
            certifies_physical_spectrum=False))

    for i, k in enumerate(ORDER):
        item = direct["estimates"][k]
        sampled = i < 5
        require(item["sampled"] is sampled)
        if strict:
            check_direct(k, item, sampled)
        row = [DN[i]]
        for r in RUNS:
            p = item[r]
            require(p["status"] in STATE)
            s = None if p["status"] == "MISSING" else p
            row.append(measure(s) if sampled else
                       fmt(s["value"]) if s else "—")
            vari.append([origin, k, r, int(sampled), p["status"], item["status"],
                         *triple(s), flags(p), flags(item)])
        causes = {"A":set(), "B":set(), "联合":set()}
        for flag in item["flags"]:
            parts = flag.split("/")
            reason = parts[-2] if "supplemental" in parts else parts[-1]
            scope = {"dmain":"A","drep":"B"}.get(parts[0], "联合")
            causes[scope].add(DIRECT[reason])
        reasons = [k+" "+"、".join(sorted(r)) for k,r in causes.items() if r]
        row.extend([STATE[item["status"]], " / ".join(reasons) or "无"])
        tables[3 if sampled else 4].append(row)

    stage = "CSV_CONTRACT"

    def check_csv(name, header, rows):
        stream = io.StringIO(newline="")
        writer = csv.writer(stream)
        writer.writerow(header.split())
        writer.writerows(rows)
        require(data[name] == stream.getvalue().encode("utf-8-sig"))

    check_csv("slopes.csv",
              "origin label channel left right primary value se jackknife_bias "
              "adjusted_lower adjusted_upper flags", slopes)
    check_csv("amplitudes.csv",
              "origin label channel time amplitude se jackknife_bias sign sign_se "
              "sign_bias effective_groups max_share flags", amps)
    check_csv("variational.csv",
              "origin observable run sampled run_status status value se jack_bias "
              "run_flags all_flags", vari)

    stage = "HTML_CONTRACT"
    page = data["index.html"].decode("utf-8").replace("\r\n", "\n")
    require(page.count(marker) == 3)
    main = page[page.index("<main>"):page.index("</main>") + 7]
    doc = ET.fromstring(main)
    caption = doc.find("./footer/p")
    require(caption is not None and len(caption) == 0)
    caption = caption.text
    require(isinstance(caption, str) and caption.strip())
    if synthetic:
        require(caption == "仅测试布局，数值全部为人为设置，不能用作物理证据。")
    else:
        require("合成排版测试" not in page and "仅测试布局" not in caption)

    # Pin CSS, explanatory captions, table headers, links and section order.
    slim = re.sub(
        r"<svg .*?</svg>|<tbody>.*?</tbody>|<strong>.*?</strong>|"
        r"<p>联合判据标记　.*?</p>", "@", page, flags=re.S)
    slim = slim.replace(marker, "#").replace(html.escape(caption), "%")
    templates = (
        "d9c5cc7db8293cfb87d9626a8a2e3f243067fa3783710e9c537a29a2c6a401eb",
        "8e360d223589f0c142f82ccec3ef2271a4917fbe1c8e8e9ab19e37834f31fc39")
    require(sha(slim.encode()) == templates[bool(tables[2])])

    expected = [t for t in tables if t]
    bodies = doc.findall(".//tbody")
    require(len(bodies) == len(expected)+4)
    for body, rows in zip(bodies, expected):
        require(len(body) == len(rows))
        for tr, row in zip(body, rows):
            require(tr.tag == "tr" and not tr.attrib)
            require(all(td.tag == "td" and not td.attrib and not len(td)
                        for td in tr))
            require([td.text for td in tr] == row)

    cards = doc.findall("./section[@id='af']/div/div")
    require(len(cards) == 2)
    for card, c in zip(cards, ("J", "phi")):
        decision = af["decisions"][c]
        require(card.findtext("strong") == STATUS[decision["status"]])
        require(card.findtext("p") == "联合判据标记　" + af_flags(decision))

    stage = "SUPPLEMENTAL_TABLES"
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from verify_supplement import verify_supplement
    require(verify_supplement(root, obj, origin))

    stage = "GRAPH_CONTRACT"
    svgs = doc.findall(".//svg")
    require(len(svgs) == 7 and svgs[-1].attrib["id"] == "gaps")
    probes = []

    def graph(index, svg):
        horizontal = index < 2
        if horizontal:
            c = ("J", "phi")[index]
            points = [window(k, 0)["slopes"][c] for k in JOBS]
            values = [0.] + [v for p in points for v in p.get("interval", [])]
            label = NAMES[c] + " 的四组短时斜率及校正区间，详见数表"
            box = "0 0 535 228"
        else:
            i = index - 2
            points = [window(k, i)["points"][c] for c in CHANNELS for k in JOBS]
            values = [0.] + [p["amplitude"]["value"] + sign*p["amplitude"]["se"]
                             for p in points for sign in (-1, 1)]
            label = f"投影时间 {TIMES[i]:.2f} 的振幅和一个标准误"
            box = "0 0 525 197"

        require(svg.attrib == {"role": "img", "aria-label": label, "viewBox": box})
        lo, hi = min(values), max(values)
        margin = (hi - lo or 1.) * (.08 if horizontal else .1)
        lo, hi = lo - margin, hi + margin

        def X(v):
            return 96 + (v-lo)/(hi-lo)*270

        def Y(v):
            return 14 + 133*(hi-v)/(hi-lo)

        it = iter(svg.iter())
        next(it)

        def take(kind, text=None, **attrs):
            e = next(it)
            require(e.tag == kind and e.text == text and not e.tail)
            require(e.attrib == {k.replace("_", "-"): str(v)
                                 for k, v in attrs.items()})

        def path(d, color, **attrs):
            take("path", d=d, stroke=color, **attrs)

        def label_at(text, x, y, size, **attrs):
            take("text", text, x=x, y=y, font_size=size, **attrs)

        if horizontal:
            take("g", font_size=12, fill="#435565")
            take("text", "步长 / 重复", x=10, y=17)
            take("text", "斜率 ± 1 标准误", x=378, y=17)

        for j in range(5):
            v = lo + (hi-lo)*j/4
            if horizontal:
                x = 96 + 270*j/4
                path(f"M{x} 28 V193", "#dce3e7")
                label_at(f"{v:.3g}", x, 211, 11, text_anchor="middle")
            else:
                path(f"M76 {Y(v)} H521", "#dce3e7")
                label_at(f"{v:.3g}", 68, Y(v)+4, 11, text_anchor="end")

        if horizontal:
            path(f"M{X(0)} 28 V193", "#364455",
                 stroke_width=1.5, stroke_dasharray="4 3")
        else:
            path(f"M76 {Y(0)} H521", "#354d60", stroke_dasharray="3 4")
            for j, c in enumerate(CHANNELS):
                x = 150 + 148*j
                label_at(NAMES[c], x, 189, 14, text_anchor="middle")
                if j:
                    path(f"M{x-74} 14 V169", "#cad4dc")

        for j, p in enumerate(points):
            k = JOBS[j % 4]
            circle = j % 4 < 2
            color = "#006783" if circle else "#943e1a"
            fill = "#fff" if p["flags"] else color
            if horizontal:
                s, y = p["estimate"], 47 + j*42
                label_at(group(k), 10, y+4, 14, fill=color)
                if s is None:
                    label_at("端点未达标", 231, y+4, 13, text_anchor="middle")
                    label_at("—", 378, y+4, 12.5)
                    continue
                x, r = X(s["value"]), 4
                a, b = map(X, p["interval"])
                path(f"M{a} {y}H{b} M{a} {y-5}v10 M{b} {y-5}v10",
                     color, stroke_width=2)
            else:
                s = p["amplitude"]
                x, y, r = 96+37*j, Y(s["value"]), 3.7
                a, b = Y(s["value"]+s["se"]), Y(s["value"]-s["se"])
                take("g")
                take("title", " · ".join((NAMES[CHANNELS[j//4]], group(k),
                                          measure(s), af_flags(p))))
                path(f"M{x} {a} V{b} M{x-5} {a}h10 M{x-5} {b}h10",
                     color, stroke_width=1.7)

            style = dict(stroke=color, stroke_width=2 if horizontal else 1.8,
                         fill=fill)
            if circle:
                take("circle", cx=x, cy=y, r=r, **style)
            else:
                take("rect", x=x-r, y=y-r, width=2*r, height=2*r, **style)
            probes.append((index, x, y, color, fill))
            if horizontal:
                label_at(measure(s), 378, y+4, 12.5)
            else:
                label_at(k[-1].upper(), x, 165, 11, text_anchor="middle")
        require(next(it, None) is None)

    for index, svg in enumerate(svgs[:6]):
        graph(index, svg)

    # The finite-dimensional energy differences share a separate horizontal scale.
    gg = svgs[-1]
    require(gg.attrib == {"viewBox":"0 0 1100 195","id":"gaps","role":"img",
                          "aria-label":"四种试探能量差和一个删群标准误"})
    require(all(e.tag in {"path","text","circle","rect"} and not len(e)
                and not e.tail and not {"transform","style","opacity","class","visibility","display"}.intersection(e.attrib)
                for e in gg))
    pts = [direct["estimates"][k][job] for k in ORDER[1:5] for job in RUNS]
    shapes = [e for e in gg if e.tag in ("circle","rect")]
    bars = [e for e in gg if e.tag=="path" and e.get("stroke-width")=="1.8"]
    raw_vals = [0.] + [p["value"]+z*p["se"] for p in pts if p["status"] != "MISSING"
                       for z in (-1,1)]
    margin = (max(raw_vals)-min(raw_vals) or 1.)*.06
    low, high = min(raw_vals)-margin, max(raw_vals)+margin
    def XG(v):
        return 106+780*(v-low)/(high-low)
    labels = [e.text for e in gg if e.tag == "text"]
    require(labels.count("缺根") == sum(p["status"] == "MISSING" for p in pts))
    require([w for w in labels if w in STATE.values()] ==
            [STATE[direct["estimates"][k]["status"]] for k in ORDER[1:5]])
    n = 0
    for index, p in enumerate(pts):
        if p["status"] == "MISSING":
            continue
        mark, bar = shapes[n], bars[n]
        odd = index%2
        y = 12 + 41*(index//2)+17*odd
        color = ("#006783","#943e1a")[odd]
        require(mark.tag == ("circle","rect")[odd] and bar.get("stroke") == mark.get("stroke") == color)
        require(mark.get("fill") == (color if p["status"] == "TRIAL_ONLY" else "#fff"))
        require(close(float(mark.get(("cx","x")[odd]))+4*odd,XG(p["value"])))
        require(close(float(mark.get(("cy","y")[odd]))+4*odd,y))
        a,b = [XG(p["value"]+z*p["se"]) for z in (-1,1)]
        require(bar.get("d") == f"M{a} {y} H{b} M{a} {y-4}v8 M{b} {y-4}v8")
        probes.append((6,XG(p["value"]),y,color,mark.get("fill")))
        n += 1
    require(n == len(shapes) == len(bars))

    stage = "RASTER_CONTRACT"
    images = {}
    for name, width in (("overview.png", 1860), ("amplitudes.png", 1740),
                        ("variational.png", 1740)):
        raw = data[name]
        require(raw.startswith(b"\x89PNG\r\n\x1a\n"))
        require(raw.endswith(b"IEND\xaeB`\x82"))
        pix = fitz.Pixmap(raw)
        require(pix.width == width and pix.height > 500 and pix.n == 3)
        require(len(set(pix.samples)) > 32)
        images[name] = pix

    # Screen coordinates of the audited 1240px Chromium template at 1.5x.
    for i, x, y, color, fill in probes:
        if i < 2:
            pix = images["overview.png"]
            scale = 805.5 / 535
            px, py = 85.5 + 883.5*i + scale*x, 573 + scale*y
        elif i == 6:
            pix = images["variational.png"]
            scale = 1.5*1116/1100
            px, py = 33+scale*x, 319.5+scale*y
        else:
            pix = images["amplitudes.png"]
            scale = 772.5 / 525
            px = 58.5 + 850.5*(i % 2) + scale*x
            py = (347 if i < 4 else 759) + scale*y
        px, py = round(px), round(py)
        stroke = tuple(bytes.fromhex(color[1:]))
        center = (255, 255, 255) if fill == "#fff" else stroke

        def contains(rgb, radius):
            return any(pix.pixel(px+a, py+b) == rgb
                       for a in range(-radius, radius+1)
                       for b in range(-radius, radius+1))

        require(contains(center, 2) and contains(stroke, 9))

    stage = "PDF_CONTRACT"

    def compact(s):
        return "".join(s.split())

    def printed(s):
        s = re.sub(r"<title>.*?</title>", "", s, flags=re.S)
        s = re.sub(r'<a href="([^"]+)">(.*?)</a>', r"\2 (\1)", s, flags=re.S)
        return compact(html.unescape(re.sub(r"<[^>]+>", "", s)))

    expected = printed(main)
    headers = [printed(v) for v in re.findall(r"<thead>(.*?)</thead>",
                                               main, flags=re.S)]
    stamp = compact(marker if synthetic else "N=12  ·  SO(3)  子空间试算")
    title = compact("模糊球 N=12　试探空间能量与短时传播")

    with fitz.open(stream=data["signals.pdf"], filetype="pdf") as pdf:
        require(not pdf.needs_pass and len(pdf) > 0)
        require(compact(pdf.metadata.get("title", "")) == title)
        require(not pdf.embfile_count())
        actual = ""
        for i, p in enumerate(pdf):
            require(not p.get_links() and p.rect.width > p.rect.height)
            require(abs(p.rect.width - 841.92) < 2)
            require(abs(p.rect.height - 594.96) < 2)
            raw = p.get_text("rawdict", flags=0, clip=fitz.INFINITE_RECT())
            top, body, bottom = [], [], []
            bounds = p.rect + (-1, -1, 1, 1)
            for block in raw["blocks"]:
                for line in block.get("lines", []):
                    for span in line["spans"]:
                        for ch in span["chars"]:
                            char = ch["c"]
                            if not char.isspace():
                                require(fitz.Rect(ch["bbox"]) in bounds)
                                require(char != "\ufffd")
                            y = ch["origin"][1]
                            target = top if y < 39 else bottom if y > 566 else body
                            target.append(char)
            require(compact("".join(top)) == stamp)
            require(compact("".join(bottom)) == f"{i+1}/{len(pdf)}")
            part = compact("".join(body))
            require(part)
            for header in headers:
                if part.startswith(header) and header in actual:
                    part = part[len(header):]
                    break
            actual += part
        require(actual == expected)

    # The previous checks deliberately implement statistics and SVG geometry
    # independently. Also compare every pixel with a *fresh* offline rendering
    # from authenticated input. Never load the candidate's HTML into a browser.
    stage = "CANONICAL_RENDER"
    import subprocess
    import tempfile
    here = Path(__file__).resolve().parent
    if not synthetic:
        from delivery import authorization, paths
        approved = authorization()
        require(approved["caption"] == caption)
        require(root.parent.name.startswith(".pending_n12_"))
        require(paths(root.parent.name[len(".pending_"):])[0]/"payload" == root)
        for family in ("direct","af"):
            require(approved[family]["display_sha256"] == digest(obj[family]))
    rebuild = """
from pathlib import Path
import json, sys
sys.path.insert(0,str(Path.cwd()))
import render
case = json.loads(sys.stdin.buffer.read())
render.deliver(case["data"], Path(sys.argv[1]), case["caption"],
               synthetic=case["synthetic"], proofs=case["proofs"])
"""
    with tempfile.TemporaryDirectory(dir=root.parent, prefix=".display_review_") as tmp:
        private = Path(tmp)
        require(private.resolve() == private and private.parent == root.parent)
        copy = private/"derived"
        request = dict(data=obj, caption=caption, synthetic=synthetic, proofs=None if synthetic else proof)
        proc = subprocess.run([sys._base_executable, "-B", "-I", "-c", rebuild, str(copy)],
                              cwd=here, input=json.dumps(request,allow_nan=False).encode(),
                              capture_output=True,timeout=60)
        require(proc.returncode == 0 and not proc.stdout)
        for name in core:
            if name != "signals.pdf":
                require((copy/name).read_bytes() == data[name])
        # Dates, object IDs and compression need not match. Check the raster
        # of every PDF page in addition to the complete text check above.
        with fitz.open(stream=data["signals.pdf"],filetype="pdf") as pdf, fitz.open(copy/"signals.pdf") as ref:
            require(len(pdf) == len(ref))
            for page, target in zip(pdf,ref,strict=True):
                require(page.rect == target.rect)
                require(page.get_pixmap(dpi=120).samples == target.get_pixmap(dpi=120).samples)

    stage = "FINAL_BINDING"
    hashes = {n: sha(b) for n, b in data.items()}
    binding = digest({"caption": caption, "proofs": proof})
    message = "OK DISPLAY sha256=" + digest(hashes) + " binding=" + binding
    code = 0

except BaseException:
    message = "FAIL " + stage
    if (globals().get("synthetic") is True and globals().get("root")
            and globals()["root"].name.startswith("figure_synthetic")):
        import traceback
        message += " at " + str([x.lineno for x in traceback.extract_tb(sys.exc_info()[2])])
    code = 1

os.write(OUT, (message + "\n").encode("ascii"))
os._exit(code)
