"""Independent, read-only verifier for the deterministic trend publication."""
import csv, hashlib, io, itertools, json, math, os, subprocess, sys, warnings, zipfile
from collections import namedtuple
from fractions import Fraction as F
from pathlib import Path

R = Path(__file__).resolve().parents[3]
B = "experiments/so3_deep/"
S = B + "study/"
CAP = B + "capped/capped1.json"
RES = B + "response/response1.json"
CUTS = ("1e-08", "1e-07", "1e-09")
G = "vacuum s j t DeltaS_J DeltaS_T ratio".split()
OH = "N depth cut".split() + G + (
    "rank_S rank_J rank_T r2_0 r2_S r2_J r2_T "
    "r0_over_s rS_over_s rJ_over_j rT_over_t flags").split()
TH = "N leg cut depth".split() + G + ["transformed_"+x for x in G] + (
    "mean connected_sq connected r0_over_connected m weight multiplicity "
    "cluster_weight point overlap_0 overlap_S overlap_J overlap_T "
    "original_flags contact_flags study_digest_match original_difference "
    "probe_sensitivity").split()
Point = namedtuple("Point", "s g q flags")

def sha(b):
    return hashlib.sha256(b).hexdigest()

def pretty(x):
    return (json.dumps(x, sort_keys=True, indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n").encode()

def git(*args):
    env = {k:v for k,v in os.environ.items() if not k.startswith("GIT_")}
    env.update(GIT_NO_LAZY_FETCH="1", GIT_OPTIONAL_LOCKS="0",
               GIT_TERMINAL_PROMPT="0", GIT_ALLOW_PROTOCOL="")
    return subprocess.run(["git", "--no-replace-objects", *args], cwd=R,
        env=env, capture_output=True, check=True, timeout=30).stdout

def read(k):
    p = R/k
    assert p.resolve(strict=True) == p and p.is_file()
    return p.read_bytes()

def pin(k):
    data = read(k)
    assert data == git("cat-file", "blob", HEAD+":"+k)
    return data

def encode(rows):
    f = io.StringIO(newline="")
    csv.writer(f, lineterminator="\n").writerows(rows)
    return f.getvalue().encode("utf-8-sig")

def archive(family, receipt, wanted):
    ticket = family+"1"
    name = family.capitalize()+"-results.zip"
    data = read(f"scratch/so3_{family}/{ticket}/{name}")
    assert sha(data) == json.loads(receipt)["sha256"]
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        names = z.namelist()
        assert not z.comment and names == sorted(set(names))
        assert all(i.filename == i.orig_filename and not i.flag_bits
                   and i.compress_type == 8 for i in z.infolist())
        meta = z.read("sources.json")
        assert receipt == pretty(dict(
            schema="so3-publication-receipt/2", ticket=ticket,
            archive=name, sha256=sha(data), sources=sha(meta), count=len(names)))
        m = json.loads(meta)
        assert meta == pretty(m) and m["schema"] == "so3-publication/2"
        assert set(m) == {"schema", "sources", "groups", "files"}
        assert names == sorted([*m["files"], "sources.json"])
        assert [n for g in m["groups"] for n in g["sizes"]] == list(range(3,13))
        if family == "response":
            assert m["sources"][CAP] == sha(pin(CAP))
        result = {}
        for k in wanted:
            result[k] = z.read(k)
            assert sha(result[k]) == m["files"][k]
        return result

def ingest(points, data, leg):
    transformed = leg is None
    prefix = "transformed_" if transformed else ""
    variant = "transformed" if transformed else "original"
    rows = list(csv.reader(io.StringIO(data.decode("utf-8-sig"),
                                      newline=""), strict=True))
    assert encode(rows) == data
    header = rows[0]
    assert header == (TH if transformed else OH)
    grid = itertools.product(range(3,13), range(2) if transformed else (leg,),
                             CUTS, range(1,9))
    for (n,l,c,d), row in zip(grid, rows[1:], strict=True):
        r = dict(zip(header, row, strict=True))
        assert (r["N"], r.get("leg", str(l)), r["cut"], r["depth"]) == (
            str(n), str(l), c, str(d))
        flags = r["original_flags" if transformed else "flags"]
        for channel, factor in (("J",2), ("T",3)):
            s,g,q = (r[prefix+k] for k in ("s",channel.lower(),"DeltaS_"+channel))
            for x in (s,g,q):
                if x:
                    assert math.isfinite(float(x)) and str(float(x)) == x
            valid = bool(s and g) and F(s)>0 and F(g)>0
            assert bool(q) == valid
            if valid:
                ref = factor*F(s)/F(g)
                assert abs(F(float(q))-ref) <= 8*F(math.ulp(float(q)))
            key = (variant, channel, l, c, d, n)
            assert key not in points
            points[key] = Point(s,g,q,flags)

def difference(a,b):
    if not a or not b:
        return ""
    value = float(F(float(b))-F(float(a)))
    assert math.isfinite(value)
    return str(value)

def direction(a,b):
    if not a.q or not b.q:
        return "?"
    cross = F(b.s)*F(a.g) - F(a.s)*F(b.g)
    low, high = float(a.q), float(b.q)
    if low == high:
        return "E"
    assert cross != 0 and (cross > 0) == (high > low)
    return "U" if cross > 0 else "D"

def reconstruct(points):
    h = "variant calibration leg cut depth".split()
    edges = [h + ("Nlow Nhigh s_low s_high denominator_low denominator_high "
                  "Delta_low Delta_high change direction original_flags_low "
                  "original_flags_high").split()]
    tracks = [h + "D8 D9 D10 D11 D12 direction_8_to_12 net_change".split()]
    grid = itertools.product(("original","transformed"), "JT",
                             range(2), CUTS, range(1,9))
    for key in grid:
        series = [points[key+(n,)] for n in range(3,13)]
        marks = []
        for n,(a,b) in enumerate(itertools.pairwise(series),3):
            tag = direction(a,b)
            edges.append([*key,n,n+1,a.s,b.s,a.g,b.g,a.q,b.q,
                          difference(a.q,b.q),tag,a.flags,b.flags])
            if n >= 8:
                marks.append(tag)
        q = [v.q for v in series[-5:]]
        tracks.append([*key,*q,"".join(marks),difference(q[0],q[-1])])
    assert (len(points),len(edges)-1,len(tracks)-1) == (1920,1728,192)
    return {"adjacent.csv":encode(edges), "N8-N12.csv":encode(tracks)}

def main():
    global HEAD
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site
            and sys.dont_write_bytecode):
        raise RuntimeError
    warnings.simplefilter("error")
    assert sys.argv[1:] == ["trend1"]
    assert Path.cwd() == R and Path(__file__).resolve() == R/S/"verify_trend.py"
    assert Path(git("rev-parse","--show-toplevel").decode().strip()).resolve() == R
    branch = b"codex/fuzzy-sphere-so3-mc"
    assert git("branch","--show-current").strip() == branch
    HEAD = git("rev-parse","--verify","HEAD").decode().strip()
    paths = [S+k for k in ("trend.py","verify_trend.py","trend.md")] + [CAP,RES]
    sources = {k:sha(pin(k)) for k in paths}
    capped = archive("capped",pin(CAP),("dimensions.csv","alternate.csv"))
    response = archive("response",pin(RES),("response.csv",))
    points = {}
    ingest(points,capped["dimensions.csv"],0)
    ingest(points,capped["alternate.csv"],1)
    ingest(points,response["response.csv"],None)
    expected = reconstruct(points)
    base = "scratch/so3_deep/trend1/"
    folder = R/base
    assert folder.resolve(strict=True) == folder
    assert {p.name for p in folder.iterdir()} == set(expected)
    for name, raw in expected.items():
        assert read(base+name) == raw
    k = S+"trend1.json"
    committed = bool(git("ls-tree",HEAD,"--",k))
    receipt = pin(k) if committed else read(k)
    assert receipt == pretty(dict(ticket="trend1",sources=sources,
        files={name:sha(raw) for name,raw in expected.items()}))
    assert sources == {k:sha(pin(k)) for k in paths}
    assert read(k) == receipt
    assert git("rev-parse","--verify","HEAD").decode().strip() == HEAD
    assert git("branch","--show-current").strip() == branch
    print("PASS",1920,1728,192,sha(receipt),int(committed))

if __name__ == "__main__":
    try:
        main()
    except BaseException as exc:
        tb = exc.__traceback__
        line = 0
        while tb:
            if tb.tb_frame.f_globals is globals():
                line = tb.tb_lineno
            tb = tb.tb_next
        print("BLOCKED",type(exc).__name__,line)
        sys.exit(1)
