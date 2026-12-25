"""Read-only post-publication audit. Run with python -I -B .../verify_brief.py brief1."""
import csv, hashlib, io, json, math, os, re, subprocess, sys, unicodedata
from importlib.metadata import version
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
BASE = "experiments/so3_deep/study/"
OUT = "scratch/so3_deep/"
TITLE = "S-scaling-2.1.0"
W, H = 914.4, 655.2
NS = list(map(str, range(3, 13)))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def pretty(x):
    return (json.dumps(x, sort_keys=True, ensure_ascii=False, indent=2,
                       allow_nan=False) + "\n").encode()


def git(*args):
    env = {k: v for k, v in os.environ.items()
           if not k.upper().startswith("GIT_")}
    env.update(GIT_NO_LAZY_FETCH="1", GIT_OPTIONAL_LOCKS="0",
               GIT_ALLOW_PROTOCOL="", GIT_TERMINAL_PROMPT="0")
    return subprocess.run(
        ["git", "--no-replace-objects", "-c", "protocol.allow=never", *args],
        cwd=ROOT, env=env, stdin=subprocess.DEVNULL, capture_output=True,
        timeout=30, check=True).stdout


def read(key):
    p = ROOT / key
    assert p.is_relative_to(ROOT) and p.resolve(strict=True) == p and p.is_file()
    assert all(not (getattr(q.lstat(), "st_file_attributes", 0) & 1024)
               for q in (p, *p.parents) if q.is_relative_to(ROOT))
    return p.read_bytes()


def unpack(raw, *names):
    with ZipFile(io.BytesIO(raw)) as z:
        b = z.read("sources.json")
        m = json.loads(b)
        assert pretty(m) == b and m["schema"] == "so3-publication/2"
        assert set(m) == {"schema", "sources", "groups", "files"}
        assert "sources.json" not in m["files"]
        assert z.namelist() == sorted([*m["files"], "sources.json"])
        assert not z.comment and all(i.orig_filename == i.filename
            and not i.is_dir() and not i.flag_bits & 1 for i in z.infolist())
        parts = [z.read(k) for k in names]
        assert all(sha(v) == m["files"][k] for k, v in zip(names, parts))
        return m, sha(b), parts


def inputs(rev):
    def pin(name):
        key = BASE + name
        b = read(key)
        assert b == git("cat-file", "blob", rev + ":" + key)
        return b

    names = ["final1.json", "brief.py", "verify_brief.py",
             "verify_render.py", "reviews/verified-final1.md"]
    pins = {k: sha(pin(k)) for k in names}
    original = pin("final1.json")
    archive = read(OUT + "final1/" + TITLE + ".zip")
    digest = sha(archive)
    assert digest == json.loads(original)["sha256"]
    m, mh, parts = unpack(archive, "DeltaS.csv", "contact.csv",
                          "DeltaS.pdf", "Response-results.zip", "retention/depth.csv")
    assert original == pretty(dict(schema="so3-publication-receipt/2",
        ticket="final1", archive=TITLE + ".zip", sha256=digest,
        sources=mh, count=len(m["files"]) + 1))
    assert m["sources"][BASE + "verify_final.py"] == sha(pin("verify_final.py"))
    trace = table(parts.pop())
    event, = (q for q in trace if (q["N"], q["leg"], q["sector"], q["root"], q["depth"])
              == ("12", "0", "S", "0", "8") and num(q, "cut")==1e-8)
    # A statement of strict positivity in this PDF needs a strictly positive recorded margin.
    assert event["flag"]=="1" and num(event, "margin")>0 and num(event, "rise")>1e-7
    assert "S_NONNESTED_0" in table(parts[0])[-1]["d8_flags"].split("|")
    _, _, (response,) = unpack(parts.pop(), "response.csv")

    key = BASE + "brief1.json"
    committed = bool(git("ls-tree", rev, "--", key))
    receipt = pin("brief1.json") if committed else read(key)
    pdf = read(OUT + "brief1/" + TITLE + ".pdf")
    assert receipt == pretty(dict(ticket="brief1", pdf=TITLE + ".pdf",
        sha256=sha(pdf), archive=digest, sources=pins))
    return (*parts, response, pdf, digest, committed, receipt)


def table(b):
    h, *rows = csv.reader(io.StringIO(b.decode("utf-8-sig"), newline=""),
                          strict=True)
    assert h and all(h) and len(h) == len(set(h))
    return [dict(zip(h, row, strict=True)) for row in rows]


def num(r, k):
    if r[k] == "":
        return None
    x = float(r[k])
    assert math.isfinite(x)
    return x


def equal(x, y):
    if x is None or y is None:
        return x is y
    return math.isfinite(y) and abs(x-y) <= 8 * max(math.ulp(x), math.ulp(y))


def calibration(r, p):
    s, j, t = [num(r, p+k) for k in "sjt"]
    valid = s is not None and (p == "explicit_" or s > 0)
    for k, mult, gap in (("DeltaS_J", 2, j), ("DeltaS_T", 3, t)):
        expected = mult*s/gap if valid and gap is not None and gap > 0 else None
        assert equal(num(r, p+k), expected)
    ratio = 2*t/(3*j) if None not in (j, t) and min(j, t) > 0 else None
    assert equal(num(r, p+"ratio"), ratio)


def arithmetic(a, b, response):
    z = [r for r in response if r["leg"] == "0" and r["depth"] == "8"
         and num(r, "cut") == 1e-8]
    assert all([r["N"] for r in rows] == NS for rows in (a, b, z))
    for r, v, q in zip(a, b, z, strict=True):
        status = r["verified_low_modes"]
        assert status == v["verified_low_modes"] and r["flags"] == v["flags"]
        assert status == (str(not r["flags"]) if int(r["N"]) <= 8 else "")
        if not status:
            assert not r["flags"]
            assert all(not x for row in (r, v) for k, x in row.items()
                       if k.startswith("explicit_"))
        for p in ("d8_", "d7_", "explicit_"):
            calibration(r, p)
        for p in ("", "transformed_"):
            calibration(q, p)
        for k in ("DeltaS_J", "DeltaS_T", "transformed_DeltaS_J",
                  "transformed_DeltaS_T", "m", "connected", "weight",
                  "r0_over_connected", "contact_flags"):
            assert q[k] == v[k]
        for k, gap in zip("0SJT", "ssjt"):
            sq, d = num(r, "r2_"+k), num(r, "d8_"+gap)
            w = math.sqrt(sq) if sq is not None and sq >= 0 else None
            expected = w/d if w is not None and d is not None and d > 0 else None
            assert equal(num(r, "r"+k+"_over_"+gap), expected)
        m, norm, w = [num(v, k) for k in ("m", "connected", "weight")]
        sq = num(q, "connected_sq")
        assert equal(norm, math.sqrt(sq) if sq >= 0 else None)
        flags = set(v["contact_flags"].split("|"))
        good = norm is not None and norm > 1e-12
        assert ("NO_NORM" in flags) == (not good)
        assert ("NO_S" in flags) == (m is None)
        expected = (m/norm)**2 if good and m is not None and \
                   "VACUUM_CLUSTER" not in flags else None
        assert equal(w, expected)
        if q["study_digest_match"] == "True":
            sq = num(r, "r2_0")
            expected = math.sqrt(sq)/norm if good and sq is not None and sq >= 0 else None
            assert equal(num(v, "r0_over_connected"), expected)
        norm, w = num(v, "explicit_norm"), num(v, "explicit_weight")
        expected = norm*math.sqrt(w) if None not in (norm, w) else None
        assert equal(num(v, "explicit_m"), expected)


def fmt(r, k, digits=4):
    x = num(r, k)
    if x is None:
        return "—"
    if k in ("weight", "explicit_weight"):
        x, digits = 100*x, 2
    return format(x, f".{digits}f")


def render(page):
    assert all(abs(x-y) < .01 for x, y in zip(page.get_size(), (W, H)))
    assert page.get_rotation() == 0
    bm = page.render(scale=5)
    try:
        return bm.to_pil().convert("RGB").copy()
    finally:
        bm.close()


def scan(page):
    im = render(page)
    text = page.get_textpage()
    glyphs = {}
    try:
        for i in range(text.count_chars()):
            c = chr(raw.FPDFText_GetUnicode(text, i))
            if c.isspace():
                continue
            assert c not in ("\0", "\ufffd")
            l, b, r, t = text.get_charbox(i)
            assert 0 <= l < r <= W and 0 <= b < t <= H
            glyphs[i] = ((l+r)/2, H-(b+t)/2, c)
    finally:
        text.close()

    def take(y, left=0, right=W, red=None):
        tol = 14 if y == 141 else 9.5
        selected = sorted((x, i) for i, (x, cy, c) in glyphs.items()
                          if left <= x < right and abs(cy-y) < tol)
        assert selected
        s = "".join(glyphs.pop(i)[2] for _, i in selected)
        if red is not None:
            box = tuple(round(v*5) for v in (left+1, y-8, right-1, y+8))
            colors = im.crop(box).getcolors(65536)
            assert colors
            ink = {(r > b > g) for _, (r, g, b) in colors if min(r, g, b) < 150}
            assert ink == {red}
        return unicodedata.normalize("NFC", s)

    return take, glyphs


def grid(get, widths, y, step, header, rows, statuses, marked):
    assert len(rows) == 10
    for i, row in enumerate([header.split(), *rows]):
        x = 42
        for j, (width, expected) in enumerate(zip(widths, row, strict=True)):
            red = i > 0 and statuses[i-1] == "False" and j in marked
            assert get(y + i*step + (3 if i else 0), x, x+width, red) == expected
            x += width
        assert abs(x+42-W) < .01


def pages(doc, a, b, digest):
    front, left = scan(doc[0])
    back, right = scan(doc[2])
    for get, page in ((front, "01"), (back, "03")):
        assert get(30) == "模糊球/SO(3)态算符对应2.1.0·g=V0=1·"+page+"/03"

    labels = {"True": "通过", "False": "未通过", "": "—"}
    status = [r["verified_low_modes"] for r in a]
    fk = ("d8_DeltaS_J d8_DeltaS_T d8_ratio r0_over_s rS_over_s "
          "explicit_DeltaS_J explicit_DeltaS_T").split()
    bk = ("m connected weight r0_over_connected explicit_m explicit_weight "
          "transformed_DeltaS_J transformed_DeltaS_T").split()
    rows = [[r["N"], *[fmt(r, k) for k in fk], labels[s]]
            for r, s in zip(a, status, strict=True)]
    grid(front, [52,100,100,79,85,85,100,100,129.4], 230, 22,
         "N ΔS(J) ΔS(T) ρ r0/s rS/s 显式ΔS(J) 显式ΔS(T) 显式低态核验",
         rows, status, {6,7,8})
    rows = [[r["N"], *[fmt(r, k) for k in bk]] for r in b]
    grid(back, [48,80,80,90,86,99,113,116,118.4], 166, 20.5,
         "N m b w(%) r0/b 显式m 显式w(%) 变换ΔS(J) 变换ΔS(T)",
         rows, status, {5,6})

    r, v = a[-1], b[-1]
    labels = ["守恒流定标ΔS(J)=2s/j", "应力张量定标ΔS(T)=3s/t",
              "两种能量单位之比ρ=2t/(3j)"]
    for x, end, label, key in zip((0,330,618), (330,618,W), labels, fk[:3]):
        assert front(111, x, end) == "N="+r["N"]+"/"+label
        assert front(141, x, end) == fmt(r, key)
    assert front(630) == "数据包"+TITLE+".zip/SHA-256"+digest
    assert back(416) == "N="+r["N"]+"的证据边界"
    s, j, t, u, w = [fmt(r, k, 5) for k in
                      "d8_s d8_j d8_t rJ_over_j rT_over_t".split()]
    assert back(440) == (f"s={s}，j={j}，t={t}。流和应力张量的相对残差"
                         f"rJ/j、rT/t分别为{u}和{w}。")
    assert back(461) == (f"第7层的两种定标是{fmt(r,'d7_DeltaS_J')}和"
                         f"{fmt(r,'d7_DeltaS_T')}。加深一层仍保留相同的"
                         "激发数上限，不能据此证明全空间收敛。")
    assert back(482) == (f"接触权重为{fmt(v,'weight')}%。微观算符可能耦合多个能级，"
                         "变分真空也有残差。仅凭量子数和权重无法唯一认定最低标量初级场。")

    # Account for remaining fixed numeric tokens without importing prose.
    for get, expected in (
        (front, {75:"2", 177:"2 3", 197:"0 5 8 1 8", 493:"",
                 518:"0", 539:"", 565:"3", 587:"1602 07982"}),
        (back, {75:"", 111:"0 0", 132:"", 513:"", 537:"8",
                558:"", 580:"", 630:""})):
        for y, tokens in expected.items():
            assert re.findall(r"[0-9]+", get(y)) == tokens.split()
    assert not left and not right


def main():
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
        raise RuntimeError
    assert sys.argv[1:] == ["brief1"]
    assert ROOT == ROOT.resolve(strict=True) == Path.cwd()
    assert Path(__file__).resolve() == ROOT / BASE / "verify_brief.py"
    assert Path(os.fsdecode(git("rev-parse", "--show-toplevel").strip())) == ROOT
    assert git("branch", "--show-current").strip() == b"codex/fuzzy-sphere-so3-mc"
    rev = git("rev-parse", "--verify", "HEAD").strip().decode("ascii")
    assert re.fullmatch(r"[0-9a-f]{40}|[0-9a-f]{64}", rev)
    assert version("pypdfium2") == "5.10.1"

    da, db, chart, response, pdf, digest, committed, receipt = inputs(rev)
    a, b = table(da), table(db)
    arithmetic(a, b, table(response))
    doc = pdfium.PdfDocument(pdf)
    original = pdfium.PdfDocument(chart)
    try:
        assert len(doc) == 3 and len(original) == 1
        x, y = render(doc[1]), render(original[0])
        assert x.size == y.size and x.tobytes() == y.tobytes()
        pages(doc, a, b, digest)
    finally:
        original.close()
        doc.close()
    assert read(BASE+"brief1.json") == receipt
    assert git("rev-parse", "--verify", "HEAD").strip().decode("ascii") == rev
    return int(committed)


if __name__ == "__main__":
    output = os.dup(1)
    try:
        with open(os.devnull, "w") as null:
            os.dup2(null.fileno(), 1)
            os.dup2(null.fileno(), 2)
            import pypdfium2 as pdfium
            import pypdfium2.raw as raw
            committed = main()
        message = f"PASS pages=3 tables=2 cells=180 committed={committed}\n"
        code = 0
    except BaseException as exc:
        tb, line = exc.__traceback__, 0
        while tb:
            if tb.tb_frame.f_globals is globals():
                line = tb.tb_lineno
            tb = tb.tb_next
        message, code = f"BLOCKED {line}\n", 1
    os.write(output, message.encode("ascii"))
    os.close(output)
    raise SystemExit(code)
