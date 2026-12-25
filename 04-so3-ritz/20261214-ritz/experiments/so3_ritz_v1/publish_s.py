"""Release only the scalar sector after all deterministic stages are authenticated."""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
import io
import json
from pathlib import Path
import re
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from proof import verify
from campaign import ROOT, SCRATCH, PREFIX, d, git, require, digest
from render_s import plot
from plotcheck import verify_positions
from verify_s import check

STAGES = ("small_check3", "grid_check1", "span_check1")
HEADERS = ("N", "rank", "status", "E_minus", "E_plus", "S2", "twice_sigma",
           "S2_over_2sqrt2N", "variance_H_exact", "gap_squared_exact", "center_H_exact")


def quantity(q):
    r = Fraction(q)
    return Decimal(r.numerator) / Decimal(r.denominator)


def record(p):
    n = p["n"]
    k = p["ranks"]["vac2"]
    s = p["scalar"]
    lower = 2 * quantity(s["variance_H"]).sqrt()
    gap = p["offsets"]["S2"]
    if gap is None:
        require(k < 2 and not p["roots"]["vac2"])
        return [n,k,"MISSING",None,None,None,str(lower),None,s["variance_H"],None,None]
    lo,hi = p["roots"]["vac2"]
    require(k == 2 and Decimal(gap) > 0)
    normalized = Decimal(gap) / (2 * Decimal(2*n).sqrt())
    return [n,k,"TRIAL",lo,hi,gap,str(lower),str(normalized),
            s["variance_H"],s["gap_squared"],s["center_H"]]


def table(rows):
    out = io.StringIO(newline="")
    w = csv.writer(out,lineterminator="\n")
    w.writerow(HEADERS)
    w.writerows(rows)
    return out.getvalue().encode("utf-8-sig")


def fmt(x):
    return format(Decimal(x),".9f") if x is not None else "缺根"


def report(rows):
    selected, = [r for r in rows if r[0]==12]
    lead = ("N = 12 的两列标量根间距为 **"+fmt(selected[5])+" V₀**。"
            "同一试探真空给出的下界为 **"+fmt(selected[6])+" V₀**。")
    if selected[5] is None:
        lead = "N = 12 缺少可报告的两列标量根。"
    lines = [
        "# 模糊球上的标量 S｜两列投影结果",
        "",
        "SO(3) Ritz 1.0.0　·　半填充　·　g = 1　·　轨道数 N　·　能量单位 V₀",
        "",lead,"",
        "## 算符与判读","",
        "A 为每个轨道填满 03 两味后取内部方向平均的试探真空。"
        "标量方向由调谐算符 𝒱 = −∂H/∂g 去掉在 A 中的期望值后作用于 A 得到。"
        "它是空间角动量 ℓ = 0、内部 SO(5) 单态、偶宇称的方向。"
        "在 A 和 HA 张成的空间求出的两支能量记为 E₋ 和 E₊。"
        "S₂ = E₊ − E₋。上支态与 (H − E₋) A 成正比。","",
        "设 σ² 为归一化 A 中 H 的方差。两列正交化后，非对角元的绝对值恰为 σ。"
        "因此 S₂ ≥ 2σ，即使没有隔离出最低的非平凡标量态，也可以出现清楚的间距。"
        "固定这两列时，解析式给出 S₂ / [2√(2N)] → 1。分母来自算符代数，未用数据拟合。","",
        "![左图显示小尺寸标量根差与涨落下界。右图显示所有尺寸相对解析首项的比值。](scalar.png)","",
        "左图的实心圆与空心方块分别表示两列根差和涨落下界。右图每条蓝色短线代表一个尺寸，虚线标出解析极限，横轴以 2 为底取对数。"
        "缺根位置单独标记。下界不表示统计误差。","",
        "对角归一的重叠矩阵仅保留严格大于最大本征值 10⁻⁹ 倍的方向。"
        "对角元非正或保留方向不足时，不报告该维数的根，所有依赖量标为缺根。","",
        "## 逐尺寸结果","",
        "| N | 秩 | E₋ | E₊ | S₂ | 2σ | S₂ / [2√(2N)] |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        lines.append("| "+" | ".join([str(row[0]), str(row[1])] + list(map(fmt,row[3:8])))+" |")
    lines.extend([
        "","## 核验范围","",
        "标量简式和另一套相干态推导逐点核对有理数矩。"
        "在 N = 2 至 17 以及 20、24、32 还用通用 Wick 收缩核对。"
        "N = 2 至 4 增加显式占据壳层检验。N = 2 至 11、13 和 17 使用直接逐行法。"
        "N = 3、4、12 同时核对历史的确定性结果。","",
        "本表保留所有预登记尺寸。缺根时不作代填。数值取自确定性求和，开方和显示有舍入。"
        "有限尺寸、变分截断和算符混合带来的偏差尚未确定。"
        "没有用蒙卡曲线、已知谱值或完整本征态进行定标、选点或修正。"
        "这些根差不能当作真实最低能隙或共形标度维数。","",
        "[下载完整精度与精确分数](scalar.csv)　·　[矢量图](scalar.pdf)　·　[来源校验](sources.json)","",
    ])
    return "\n".join(lines).encode("utf8")


def pin(path):
    raw = path.read_bytes()
    require(raw == git("cat-file","blob","HEAD:"+path.relative_to(ROOT).as_posix()))
    return digest(raw)


def publish(ticket):
    require(re.fullmatch("s_report[1-9][0-9]*", ticket))
    location = SCRATCH / ticket
    pending = SCRATCH / (".pending_" + ticket)
    record_path = HERE / (ticket+".json")
    require(not any(p.exists() for p in (location,pending,record_path)))
    require(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    docs = {k:pin(HERE/k) for k in
            ("plan.md","plan.json","proof.py","campaign.py","publication.md",
             "publish_s.py","render_s.py","verify_s.py")}
    pin(HERE/"vector1.json")
    vector = d.read(HERE/"vector1.json")
    require(pin(HERE/"plotcheck.py")==vector["sources"]["plotcheck.py"])
    test = d.read(HERE/"fixture3.json")
    pin(HERE/"fixture3.json")
    require(all(test["sources"][k]==docs[k] for k in ("render_s.py","verify_s.py")))
    spec = d.read(HERE/"plan.json")
    for name in spec["modules"]["produce_v1"]:
        pin(ROOT/name)
    locks = {s:pin(HERE/"proofs"/(s+".json")) for s in STAGES}
    manifest = dict(files=docs, proofs=locks, inputs={},
                    commit=git("rev-parse","HEAD").decode().strip(), version="1.0.0")
    payload, rows = {}, []
    with localcontext() as ctx:
        ctx.prec = 80
        for stage in STAGES:
            plan = spec["stages"][stage]
            primary = plan["source"]
            key, = [k for k,job in spec["stages"][primary]["jobs"].items()
                    if job["cases"].get("scalar_only") is True]
            data = verify(stage, publish=True)
            require(set(data)=={key})
            b = data[key].encode("ascii")
            raw = json.loads(b)
            require(raw["scalar_only"] is True and raw["schema"]=="so3-ritz/1")
            require(raw["version"]=="1.0.0" and raw["model"]["g"]==1)
            require([p["n"] for p in raw["points"]] ==
                    spec["stages"][primary]["jobs"][key]["cases"]["sizes"])
            manifest["inputs"][key] = dict(sha256=digest(b),
                job=d.read(HERE/"records"/(primary+".json"))["jobs"][key]["id"])
            payload["raw/"+key+".json"] = b
            rows.extend(record(p) for p in raw["points"])
        payload["scalar.csv"] = table(rows)
        payload["report.md"] = report(rows)
    images, meta = plot(rows)
    payload.update(images)
    manifest["plot"] = meta
    manifest["output"] = {k:digest(b) for k,b in payload.items()}
    payload["sources.json"] = (json.dumps(manifest,sort_keys=True,indent=2)+"\n").encode("utf8")
    require(check(payload) is True)
    require(verify_positions(payload,rows,scalar=True)>0)
    pending.mkdir(mode=0o700, exist_ok=False)
    pack = pending/"S-results.zip"
    with zipfile.ZipFile(pack, "x", compression=zipfile.ZIP_DEFLATED) as z:
        for k,b in sorted(payload.items()):
            path = pending/k
            path.parent.mkdir(exist_ok=True)
            with path.open("xb") as f:
                f.write(b)
            z.writestr(k,b)
    with zipfile.ZipFile(pack) as z:
        require(z.namelist() == sorted(payload) and z.testzip() is None)
        require(all(z.read(k)==(pending/k).read_bytes()==b for k,b in payload.items()))
    receipts = {k:digest(b) for k,b in payload.items()}
    receipts[pack.name] = digest(pack.read_bytes())
    pending.rename(location)
    d.write(record_path, dict(ticket=ticket, verified=True, sources=docs, proofs=locks,
                              files=receipts, points=len(rows), commit=manifest["commit"]))
    print("S REPORT VERIFIED",len(rows),receipts[pack.name])


if __name__ == "__main__":
    try:
        publish(sys.argv[1])
    except BaseException:
        sys.exit("S PUBLICATION BLOCKED")
