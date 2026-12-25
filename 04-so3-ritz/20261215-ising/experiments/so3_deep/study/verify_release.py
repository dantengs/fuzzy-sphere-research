"""Independent, read-only verifier for the combined SO(3) study.

Usage: python -I -B -S experiments/so3_deep/study/verify_release.py study1

Trust roots are the approved local receipts, independently verified component
publications and fixed code archive digest. Checks figure coordinates and
container integrity, without rendering or replaying microscopic calculations.
Prepared from source alone. Not executed or tested against physical data.
"""
import csv
import hashlib
import io
import json
import math
import re
import sys
import warnings
import zipfile
from fractions import Fraction as Q
from pathlib import Path

BASE = Path("experiments/so3_deep")
HERE = BASE / "study"
DEST = Path("scratch/so3_deep")
CODE = "so3-spectrum-2.0.0.zip"
TITLE = "S-study-2.0.0.zip"
CODE_SHA = "ffd482892b5743b27b2a1382cab403f8ff217066f762143447075428fadc23be"
KINDS = ("Block", "Control", "Residual", "Scales")
INPUTS = (("estimates",), ("dimensions", "depths", "cross-space"),
          ("residuals",), ("scales",))
HEAD = (
    "N DeltaS_J2 DeltaS_T2 scale_T2_over_J2 s J2 T2 DeltaS_Jblock DeltaS_Tblock "
    "pair_J2 all2_J2 r0_over_s rS_over_s rJ_over_j2 rT_over_t2 "
    "rPairVac_over_j2 rPairVac_over_t2 deep_J deep_T deep_ratio "
    "verified_low_modes depth2_matches flags status_J2 status_T2 "
    "status_Jblock status_Tblock status_pair_J2 status_all2_J2"
).split()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def pretty(x):
    return (json.dumps(x, ensure_ascii=False, sort_keys=True, indent=2,
                       allow_nan=False) + "\n").encode()


def parse(b):
    x = json.loads(b)
    assert pretty(x) == b
    return x


def read(p):
    assert not p.is_absolute() and ".." not in p.parts
    for a in (p, *p.parents):
        st = a.lstat()
        assert not a.is_symlink() and not getattr(st, "st_file_attributes", 0) & 1024
    assert p.is_file() and p.resolve() == Path.cwd() / p
    return p.read_bytes()


def publication(home, folder, ticket, title, wanted, embedded=None):
    raw = read(folder / title)
    receipt = read(home / (ticket + ".json"))
    manifest = read(folder / "sources.json")
    m = parse(manifest)
    assert set(m) == {"schema", "files", "groups", "sources"}
    assert m["schema"] == "so3-publication/2"
    assert all(re.fullmatch("[0-9a-f]{64}", h)
               for h in [*m["files"].values(), *m["sources"].values()])
    names = set(m["files"])
    assert "sources.json" not in names and wanted <= names
    assert receipt == pretty(dict(schema="so3-publication-receipt/2",
        ticket=ticket, archive=title, sha256=sha(raw),
        sources=sha(manifest), count=len(names) + 1))
    if embedded is None:
        assert names == wanted
        assert {p.name for p in folder.iterdir()} == names | {title, "sources.json"}
    else:
        assert embedded == raw
    data = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert not z.comment and z.namelist() == sorted([*names, "sources.json"])
        assert z.read("sources.json") == manifest
        for info in z.infolist():
            k = info.filename
            assert info.orig_filename == k and not info.is_dir()
            assert re.fullmatch(r"[A-Za-z0-9_./-]+", k) and ".." not in k
            assert not k.startswith("/") and not info.flag_bits & 1
            assert info.external_attr >> 16 == 0o100644
            assert info.compress_type == zipfile.ZIP_DEFLATED
            if k in wanted:
                b = z.read(info)
                assert len(b) == info.file_size and sha(b) == m["files"][k]
                assert b == read(folder / k)
                data[k] = b
    return m, data, receipt


def packages(ticket):
    names = {k + "-results.zip" for k in KINDS}
    names.update((CODE, "readback.py", "DeltaS.csv", "README.md",
                  "DeltaS.png", "DeltaS.pdf", "DeltaS-points.json"))
    m, data, _ = publication(HERE, DEST / ticket, ticket, TITLE, names)
    paths = [BASE / "release2.json", BASE / "artifacts.py",
             HERE / "readback.py", HERE / "publish.py"]
    assert data["readback.py"] == read(HERE / "readback.py")
    release = json.loads(read(BASE / "release2.json"))
    assert (release["ticket"], release["version"]) == ("release2", "2.0.0")
    assert data[CODE] == read(DEST / "release2" / CODE)
    assert sha(data[CODE]) == release["archive"] == CODE_SHA
    with zipfile.ZipFile(io.BytesIO(data[CODE])) as z:
        prefix = CODE[:-4] + "/"
        files = release["files"]
        assert len(files) == 28
        assert sorted(z.namelist()) == sorted(prefix + k for k in [*files, "SHA256SUMS"])
        sums = z.read(prefix + "SHA256SUMS")
        assert sha(sums) == release["metadata"]
        pairs = [s.split("  ", 1) for s in sums.decode("ascii").splitlines()]
        assert len(pairs) == len(files) and {k: h for h, k in pairs} == files
        assert all(sha(z.read(prefix + k)) == h for k, h in files.items())

    inputs, links = {}, {}
    assert len(m["groups"]) == 4
    for i, (kind, group) in enumerate(zip(KINDS, m["groups"])):
        key, tag = kind.lower(), group["ticket"]
        assert re.fullmatch(key + r"[1-9][0-9]*", tag)
        name = kind + "-results.zip"
        assert group == dict(kind=kind, ticket=tag, archive=name, sha256=sha(data[name]))
        home = BASE if not i else BASE / key
        folder = (DEST if not i else Path("scratch") / ("so3_" + key)) / tag
        doc = home / (tag + ".json")
        paths.extend((home / "verify_release.py", doc))
        sub, tables, receipt = publication(home, folder, tag, name,
            {v + ".csv" for v in INPUTS[i]}, data[name])
        sources = sub["sources"]
        assert sources[(BASE / "artifacts.py").as_posix()] == sha(read(BASE / "artifacts.py"))
        assert all(sources[p] == h for p, h in links.items())
        if not i:
            assert sources[(BASE / "release2.json").as_posix()] == sha(read(BASE / "release2.json"))
        if i < 2:
            links[doc.as_posix()] = sha(receipt)
        groups = sub["groups"]
        assert len(groups) == len({g["stage"] for g in groups}) == 3
        limits = ((2, 6, 9, 13), (3, 5, 7, 8), (3, 6, 9, 13), (3, 6, 9, 13))[i]
        assert [g["sizes"] for g in groups] == [
            list(range(a, b)) for a, b in zip(limits, limits[1:])]
        for g in groups:
            assert set(g) == {"stage", "sizes", "raw", "calibration"}
            assert re.fullmatch("[0-9a-f]{64}", g["calibration"])
            assert (home / "proofs" / (g["stage"] + ".json")).as_posix() in sources
        inputs.update(tables)
    assert m["sources"] == {p.as_posix(): sha(read(p)) for p in paths}
    return data, inputs


def index(inputs, name, keys, lo=3, hi=12):
    stream = io.StringIO(inputs[name + ".csv"].decode("utf-8-sig"), newline="")
    rows = csv.reader(stream, strict=True)
    head = next(rows)
    assert len(head) == len(set(head)) and all(head)
    result = {}
    for values in rows:
        assert len(values) == len(head)
        r = dict(zip(head, values))
        n = int(r["N"])
        assert str(n) == r["N"] and lo <= n <= hi
        k = (n, *(r[f] for f in keys.split()))
        assert k not in result
        result[k] = r
    assert {k[0] for k in result} == set(range(lo, hi + 1))
    return result


def number(s):
    if s == "":
        return None
    assert math.isfinite(float(s))
    return Q(s)


def near(s, target, tol=Q("1e-13")):
    x = number(s)
    if target is None:
        assert x is None
    else:
        assert x is not None and abs(x - target) <= tol * max(1, abs(target))


def ratio(x, y, factor=1):
    return factor * x / y if x is not None and y is not None and y > 0 else None


def rho(j, t):
    return ratio(t, j, Q(2, 3)) if t is not None and t > 0 else None


def width(r, gap):
    v, e = (number(r[k]) for k in ("r2", "sensitivity"))
    assert e >= 0 and v >= -e
    near(r["gap"], gap)
    if v <= e:
        assert r["status"] == "ROUNDOFF" and r["r"] == r["r_over_gap"] == ""
        return None
    assert r["status"] == "RESOLVED"
    w = number(r["r"])
    assert w > 0 and abs(w*w - v) <= v / 10**13
    assert float(w) == math.sqrt(float(v))
    near(r["r_over_gap"], ratio(w, gap))
    return w


def reconstruct(inputs):
    block = index(inputs, "estimates", "space", 2)
    ctrl = index(inputs, "dimensions", "", 3, 7)
    depths = index(inputs, "depths", "requested", 3, 7)
    cross = index(inputs, "cross-space", "sector index", 3, 7)
    scalar = index(inputs, "residuals", "space index")
    scales = index(inputs, "scales", "channel index")
    assert (len(block), len(ctrl), len(depths), len(cross)) == (55, 5, 50, 20)
    assert set(block) == {(n, k) for n in range(2, 13)
                          for k in ("pair", "shared1", "shared2", "all1", "all2")}
    rows = []
    for n in range(2, 13):
        main, pair, all2 = (block[n, k] for k in ("shared2", "pair", "all2"))
        j, t = (number(main[k]) for k in ("J2", "T2"))
        near(main["scale_T2_over_J2"], rho(j, t), Q("1e-65"))
        statuses = []
        for r, key in [(main, k) for k in ("J2", "T2", "Jblock", "Tblock")] + [
                (pair, "J2"), (all2, "J2")]:
            s, g = number(r["s"]), number(r[key])
            assert s is None or s > 0
            if key == "J2":
                assert g == j
            status = ("MISSING_S" if s is None else "MISSING_SCALE" if g is None
                      else "NONPOSITIVE_SCALE" if g <= 0 else "CONDITIONAL")
            assert r["status_" + key] == status
            near(r["DeltaS_" + key], ratio(s, g, 2 if key[0] == "J" else 3), Q("1e-65"))
            statuses.append(status)
        ratios, deep = [None]*6, [""]*6
        if n == 2:
            assert j is t is None and all(r["s"] == "" for r in (main, pair, all2))
        else:
            for r in (main, pair, all2):
                a, b = (scalar[n, r["space"], i] for i in ("0", "1"))
                near(r["vacuum"], number(a["E"]), Q("1e-60"))
                near(r["s"], number(b["E"]) - number(a["E"]), Q("1e-60"))
                assert r["J2"] == main["J2"] and r["T2"] == main["T2"]
            low, high = (scalar[n, "shared2", i] for i in ("0", "1"))
            vac, other = (scalar[n, "pair", i] for i in ("0", "1"))
            s = number(high["E"]) - number(low["E"])
            base = number(vac["E"])
            w = width(vac, number(other["E"]) - base)
            gaps, widths = [], []
            for k, expected in (("J", j), ("T", t)):
                r = scales[n, k, "0"]
                rank = int(r["rank"])
                assert rank in (1, 2) and rank == max(1, int(r["retained"]))
                assert (r["rank_status"] == "FULL") == (rank == 2)
                assert r["rank_status"] in ("FULL", "ZERO_IMAGE", "DEPENDENT", "CUTOFF")
                assert {i for z, c, i in scales if (z, c) == (n, k)} == set(map(str, range(rank)))
                near(r["pair_vacuum"], base, Q("1e-43"))
                energy = number(r["E"]) if rank == 2 else None
                gap = energy - number(r["pair_vacuum"]) if energy is not None else None
                near(main[k + "2"], gap, Q("1e-60"))
                near(main[k + "block"], energy - number(low["E"]) if energy is not None else None,
                     Q("1e-60"))
                gaps.append(gap)
                widths.append(width(r, gap))
            ratios = [ratio(width(low, s), s), ratio(width(high, s), s),
                      *[ratio(x, g) for x, g in zip(widths, gaps)],
                      *[ratio(w, g) for g in gaps]]
        if 3 <= n <= 7:
            c = ctrl[n,]
            assert c["verified_low_modes"] == str(not c["flags"])
            assert not c["flags"] or all(c["flags"].split("|"))
            end = depths[n, "64"]
            fields = ("s", "j", "t", "DeltaS_J", "DeltaS_T", "scale_ratio")
            assert all(c[k] == end[k] for k in fields)
            ds, dj, dt = (number(c[k]) for k in fields[:3])
            near(c["DeltaS_J"], ratio(ds, dj, 2))
            near(c["DeltaS_T"], ratio(ds, dt, 3))
            near(c["scale_ratio"], rho(dj, dt))
            matches = []
            for k, i in (("S", "0"), ("S", "1"), ("J", "0"), ("T", "0")):
                x = cross[n, k, i]
                ref = scalar[n, "shared2", i] if k == "S" else scales[n, k, i]
                a, b = float(x["control_root"]), float(ref["E"])
                assert math.isfinite(a) and float(x["block_root"]) == b
                err, lim = abs(a-b), 2e-9 * max(1., abs(b))
                assert float(x["abs_difference"]) == err and float(x["tolerance"]) == lim
                assert x["actual_depth"] == depths[n, "2"]["actual_" + k]
                assert x["control_rank"] == depths[n, "2"]["rank_" + k]
                ok = x["control_rank"] == x["block_rank"] and err <= lim
                assert x["consistent"] == str(ok)
                matches.append(ok)
            assert c["depth2_matches"] == str(all(matches))
            deep = [c[k] for k in (*fields[3:], "verified_low_modes", "depth2_matches", "flags")]
        row = [str(n), *[main[k] for k in HEAD[1:9]], pair["DeltaS_J2"], all2["DeltaS_J2"],
               *["" if v is None else format(float(v), ".16g") for v in ratios],
               *deep, *statuses]
        assert len(row) == len(HEAD)
        rows.append(row)
    return rows


def report(data, rows):
    def fmt(v):
        return format(float(v), ".7g") if v else "—"

    def line(values):
        return "| " + " | ".join(values) + " |"

    expected = []
    for header, cols, selected in (
        ("N|J₂ 主值|T₂ 交叉值|ρ|J 换真空|T 换真空|pair 用 J₂|all2 用 J₂",
         (1, 2, 3, 7, 8, 9, 10), rows),
        ("N|深投影 J|深投影 T|ρ|低态核对|同深度复算|标记", (17, 18, 19), rows[:5]),
        ("N|r₀/s|rₛ/s|rⱼ/j₂|rₜ/t₂|rᵦ/j₂|rᵦ/t₂", range(11, 17), rows)):
        labels = header.split("|")
        expected.extend((line(labels), line(["---:"]*len(labels))))
        for r in selected:
            values = [r[0], *[fmt(r[i]) for i in cols]]
            if cols[0] == 17:
                values.extend(("通过" if r[20] == "True" else "未通过",
                               "一致" if r[21] == "True" else "不一致",
                               r[22].replace("|", "、") or "无"))
            assert len(values) == len(labels)
            expected.append(line(values))
    text = data["README.md"].decode("utf-8")
    assert [s for s in text.splitlines() if "|" in s] == expected
    a, b, c = map(fmt, rows[-1][1:4])
    lead = f"**N = 12**　按守恒流候选 J 定标得到 {a}，按应力张量候选 T 定标得到 {b}。两种能量单位之比 ρ 为 {c}。"
    assert text.split("\n\n")[2].startswith(lead) and text.count("**N = 12**") == 1
    assert text.count("![标度维数与能量宽度](DeltaS.png)") == 1


def figures(data, rows):
    panels = parse(data["DeltaS-points.json"])
    specs = (
        ("Primary estimates and deeper checks", (("J", 1), ("T", 2),
            ("Deep J", 17), ("Deep T", 18))),
        ("Reference energy units", (("V2", 3), ("Deep", 19))),
        ("Full energy widths of scalar states", (("Vacuum", 11), ("Scalar", 12))),
        ("Energy widths at the reference scales", (("$J/j_2$", 13), ("$T/t_2$", 14),
            ("Vacuum / $j_2$", 15), ("Vacuum / $t_2$", 16))))
    assert len(panels) == 4
    for p, (title, series) in zip(panels, specs):
        assert set(p) == {"title", "series", "bounds", "xlim", "ylim"}
        assert p["title"] == title
        left, bottom, right, top = p["bounds"]
        assert 0 <= left < right <= 1 and 0 <= bottom < top <= 1
        x0, x1 = p["xlim"]
        y0, y1 = p["ylim"]
        assert x0 < 3 and x1 > 12 and y0 < y1
        expected, flagged = [], []

        def append(label, values):
            points = [[n, float(v)] for n, v in values if v]
            missing = [n for n, v in values if not v]
            assert all(x0 < n < x1 and y0 < v < y1 for n, v in points)
            expected.append(dict(series=label, points=points, missing=missing))

        for label, col in series:
            values = [(int(r[0]), r[col]) for r in rows if col < 17 or r[20] == "True"]
            append(label, values)
            if col >= 17:
                flagged.extend((int(r[0]), r[col]) for r in rows if r[20] == "False")
        if flagged:
            append("Flagged", flagged)
        assert pretty(p["series"]) == pretty(expected)
    png, pdf = data["DeltaS.png"], data["DeltaS.pdf"]
    assert png.startswith(b"\x89PNG\r\n\x1a\n") and png.endswith(b"IEND\xaeB`\x82")
    assert pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF")


def main():
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError
    assert Path(__file__).absolute() == Path.cwd() / HERE / "verify_release.py"
    assert len(sys.argv) == 2 and re.fullmatch(r"study[1-9][0-9]*", sys.argv[1])
    data, inputs = packages(sys.argv[1])
    rows = reconstruct(inputs)
    assert [int(r[0]) for r in rows] == list(range(2, 13))
    out = io.StringIO(newline="")
    csv.writer(out, lineterminator="\n").writerows([HEAD, *rows])
    assert out.getvalue().encode("utf-8-sig") == data["DeltaS.csv"]
    report(data, rows[1:])
    figures(data, rows[1:])


if __name__ == "__main__":
    try:
        with warnings.catch_warnings():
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
    else:
        print("PASS archives=6 groups=4 sizes=11 tables=3 panels=4")
