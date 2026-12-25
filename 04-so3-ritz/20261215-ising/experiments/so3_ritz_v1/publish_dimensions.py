"""Calibrate only authenticated deterministic archives under the locked V1 rule."""
import csv
from decimal import Decimal, localcontext
from io import StringIO
import json
from pathlib import Path
import re
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
AUX = HERE.parents[1] / "so3_dimensions"
sys.path[:0] = [str(HERE), str(AUX)]
from proof import verify
from campaign import ROOT, SCRATCH, d, digest, git, require
from dimensions import compute, encode
from verify_dimensions import check_dimensions, check_norms
from render_dimensions import chart
from plotcheck import verify_positions


STAGES = ("small_check3","grid_check1","span_check1")
TARGETS = ("rsmall","rgrall","rspall")
SIZES = [*range(2,18),20,24,32]


def pin(p):
    current = p.read_bytes()
    require(current == git("cat-file","blob","HEAD:"+p.relative_to(ROOT).as_posix()))
    return digest(current)


def label(value):
    return "—" if value is None else f"{value:.7f}"


def summary(rows):
    ref, = [r for r in rows if r[0] == 12]
    text = [
        "# 单态标量 S 的有限尺寸标度维数估计",
        "",
        "SO(3) Ritz 1.0.0　·　半填充　·　g = 1　·　N 为球面轨道数　·　确定性投影",
        "",
        "**N = 12**　同深度守恒流标定给出 **"+label(ref[5])+"**，"
        "一列应力张量标定给出 **"+label(ref[6])+"**。两种单位之比为 **"+label(ref[8])+"**。",
        "",
        "这些量用于检查试探空间能否分辨出低能标量。横线表示相应比值没有定义，具体原因见 CSV。"
        "结果没有蒙卡抽样误差。小数位仅表示数值计算的精度，通道混合、有限尺寸和试探空间截断的误差尚未定量。",
        "",
        "![左侧为同一尺寸的三种标定，右侧为两种能量单位的比值。](dimensions.png)",
        "",
        "竖虚线标记 N = 12，右图水平虚线对应单位一致。下沿叉号表示该尺寸至少一项比值缺失。"
        "空心符号和实心圆若重合，表示对应数值接近。所有点均为直接计算值。",
        "",
        "## 定义和读法",
        "",
        "若在三维共形场论的标度区，球面能隙应满足 Eₐ − E₀ = (v/R) Δₐ。"
        "R 是半径，v 是共同传播速度。守恒流 J 的保护维数是 2，应力张量 T 是 3。"
        "这两个常数只用于求根后的单位换算。"
        "参见 [圆柱量子化](https://arxiv.org/pdf/1602.07982#page=31)和"
        "[守恒算符](https://arxiv.org/pdf/1602.07982#page=40)。",
        "",
        "s 是空间角动量 ℓ = 0、内部 SO(5) 单态的上支和下支能量之差。"
        "j₁、j₂ 分别为一列和两列投影下的 ℓ = 1 伴随表示最低根减同列数真空。"
        "t₁ 是一列投影下的 ℓ = 2 单态最低根减一列真空。"
        "主估计为 2s/j₂。其他标定用作诊断，不参与择优或平均。"
        "若两种受保护算符的身份和标度假设成立，且计算已收敛，(t₁/3)/(j₂/2) 应趋于 1。",
        "",
        "| N | Δ̂S（J₂） | Δ̂S（T₁） | Δ̂S（J₁） | 2t₁/(3j₂) | 2t₁/(3j₁) |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        text.append("| "+" | ".join([str(r[0]),*map(label,r[5:10])])+" |")
    text.extend([
        "", "## 有限尺寸能隙", "",
        "单位为 V₀，所有符号原样保留。标定分母非正或缺根时，依赖它的维数不定义。",
        "",
        "| N | s | j₂ | t₁ | j₁ |",
        "|---:|---:|---:|---:|---:|",
    ])
    for r in rows:
        text.append("| "+" | ".join([str(r[0]),*map(label,r[1:5])])+" |")
    text.extend([
        "","## 物理限制","",
        "两列空间由试探真空 A 和 HA 张成。去掉 A 的分量后，调谐算符 −∂H/∂g 只提供这第二个方向。"
        "在这两列中，上下支间距 s 必定大于等于 A 中能量标准差的两倍，且 s/V₀ 的解析首项为 2√(2N)。"
        "这会把真空涨落计入标量分裂。即使 j₂ 和 t₁ 都表现良好，也不能据此认定已隔离出最低的非平凡标量 S。",
        "",
        "没有假设 g = 1 已处在临界标度区。算符的量子数仅约束表示，同一表示内还可能存在其他初级算符或后裔态。"
        "未对这些数值作连续极限外推。单独计算 s 的其他尺寸没有同尺寸的保护通道，未换算成维数。",
        "",
        "表内 19 个尺寸均由独立实现从有理数矩重建特征方程后复核。"
        "原始矩的投影推导和独立复算见源码包。"
        "CSV 中的 CONDITIONAL 表示有条件的标定，MISSING_S 和 MISSING_SCALE 表示缺根，NONPOSITIVE_SCALE 表示标定能隙非正。",
        "",
        "[完整精度 CSV](dimensions.csv)　·　[PDF 图](dimensions.pdf)　·　[作业和文件摘要](sources.json)",
        "",
    ])
    return "\n".join(text).encode("utf8")


def validate_publication(docs, payload):
    table = payload["dimensions.csv"]
    require(check_dimensions(docs,table) is True)
    csv_rows = list(csv.reader(StringIO(table.decode("utf-8-sig"))))[1:]
    md = payload["dimensions.md"].decode()
    display = [line for line in md.splitlines() if re.match(r"^\| [0-9]+ \|",line)]
    require(len(display)==2*len(SIZES))
    for i,row in enumerate(csv_rows):
        require(int(row[0]) == SIZES[i])
        fmt = ["—" if not v else format(Decimal(v), ".7f") for v in row[1:10]]
        require(display[i] == "| " + " | ".join([row[0]]+fmt[4:]) + " |")
        require(display[i+len(SIZES)] == "| " + " | ".join([row[0]]+fmt[:4]) + " |")
        if row[0]=="12":
            require(re.findall(r"\*\*([^*\n]*)\*\*",md)==["N = 12",fmt[4],fmt[5],fmt[7]])
    require(payload["dimensions.pdf"].startswith(b"%PDF-"))
    png = payload["dimensions.png"]
    require(png[:8]==b"\x89PNG\r\n\x1a\n" and int.from_bytes(png[16:20],"big")==2280
            and int.from_bytes(png[20:24],"big")==1080)


def make(docs):
    rows = compute(docs)
    require([r[0] for r in rows] == SIZES)
    payload = {"dimensions.csv":encode(rows)}
    require(check_dimensions(docs,payload["dimensions.csv"]) is True)
    with localcontext() as ctx:
        ctx.prec = 80
        payload["dimensions.md"] = summary(rows)
    figures, meta = chart(rows)
    payload.update(figures)
    meta["pdf_coordinates"] = verify_positions(payload,rows)
    validate_publication(docs, payload)
    return payload, meta


def publish(ticket):
    require(re.fullmatch("dimensions[1-9][0-9]*",ticket))
    out = SCRATCH / ticket
    pending = SCRATCH / (".pending_"+ticket)
    receipt = HERE/(ticket+".json")
    require(not any(p.exists() for p in (pending,out,receipt)))
    require(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    sources = {p.relative_to(ROOT).as_posix():pin(p) for p in
               [*(HERE/s for s in ("plan.md","plan.json","proof.py","campaign.py","dimensions.md",
                                   "publish_dimensions.py","render_dimensions.py","test_dimensions.py","plotcheck.py")),
                AUX/"dimensions.py", AUX/"verify_dimensions.py"]}
    marker = HERE/"dimfixture3.json"
    sources[marker.relative_to(ROOT).as_posix()] = pin(marker)
    test = d.read(marker)
    require(test["synthetic"] is True and set(test["results"])=={"flat","slope","holes","separate"})
    require(all(m["rejections"]==19 for m in test["results"].values()))
    require(test["sources"]=={k:v for k,v in sources.items() if Path(k).name in
            {"test_dimensions.py","publish_dimensions.py","render_dimensions.py","plotcheck.py",
             "dimensions.py","verify_dimensions.py"}})
    info = dict(commit=git("rev-parse","HEAD").decode().strip(),version="1.0.0",
                files=sources,inputs={},proofs={},sizes=SIZES)
    docs = []
    for stage,key in zip(STAGES,TARGETS,strict=True):
        info["proofs"][stage] = pin(HERE/"proofs"/(stage+".json"))
        primary = d.read(HERE/"plan.json")["stages"][stage]["source"]
        data = verify(stage,publish=True,dimensions=True)
        require(list(data)==[key])
        raw = data[key].encode("ascii")
        doc = json.loads(raw)
        docs.append(doc)
        info["inputs"][key] = dict(sha256=digest(raw),
            job=d.read(HERE/"records"/(primary+".json"))["jobs"][key]["id"])
    require(check_norms(docs) is True)
    payload,info["plot"] = make(docs)
    # Only release vacuum, J and T. The other channels stay inside the authenticated archive.
    for key,doc in zip(TARGETS,docs,strict=True):
        slim = {"schema":"so3-ritz-selected-moments/1","source":key,
                "points":[{"n":p["n"], "moments":{k:p["moments"][k] for k in ("vac","J","T")}}
                          for p in doc["points"]]}
        payload["moments/"+key+".json"] = (json.dumps(slim,sort_keys=True,indent=2)+"\n").encode()
    info["output"] = {k:digest(v) for k,v in payload.items()}
    payload["sources.json"] = (json.dumps(info,sort_keys=True,indent=2)+"\n").encode()
    pending.mkdir(mode=0o700,exist_ok=False)
    archive = pending/"DeltaS.zip"
    with zipfile.ZipFile(archive,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for name,raw in sorted(payload.items()):
            path = pending/name
            path.parent.mkdir(exist_ok=True)
            with path.open("xb") as f:
                f.write(raw)
            z.writestr(name,raw)
    with zipfile.ZipFile(archive) as z:
        require(z.namelist()==sorted(payload) and z.testzip() is None)
        require(all(z.read(k)==(pending/k).read_bytes()==b for k,b in payload.items()))
    receipts = {k:digest(b) for k,b in payload.items()}
    receipts[archive.name] = digest(archive.read_bytes())
    pending.rename(out)
    d.write(receipt,dict(ticket=ticket,verified=True,commit=info["commit"],verified_sizes=SIZES,
                         files=receipts,proofs=info["proofs"],sources=sources))
    print("DELTA S VERIFIED",len(SIZES),receipts[archive.name])


if __name__ == "__main__":
    try:
        publish(sys.argv[1])
    except BaseException:
        sys.exit("DIMENSION PUBLICATION BLOCKED")
