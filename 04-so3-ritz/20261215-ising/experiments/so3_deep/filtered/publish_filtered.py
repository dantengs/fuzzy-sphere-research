"""Publish the complete filtered control alongside the original, without data feedback."""
import csv
import io
import json
from pathlib import Path
import re
import sys
import zipfile


if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"control"
sys.path.insert(0,str(HERE))
from campaign import ROOT, SCRATCH, git
from proof import verify
from check_order import check as order
sys.path.insert(0,str(OLD))
import publish_control as base
from artifacts import bundle, canonical, csv_data, digest, f, markdown, need, source_hashes

need(Path(base.__file__).resolve()==OLD/"publish_control.py")
need(base.verify is verify and base.check_order is order)
need(base.read_block.__globals__["HERE"]==OLD)


def previous():
    proof = json.loads((OLD/"control1.json").read_bytes())
    path = ROOT/"scratch/so3_control/control1/Control-results.zip"
    raw = path.read_bytes()
    need(proof["ticket"]=="control1" and proof["archive"]==path.name and
         digest(raw)==proof["sha256"])
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        src = z.read("sources.json")
        table = z.read("dimensions.csv")
        need(digest(src)==proof["sources"])
        need(digest(table)==json.loads(src)["files"]["dimensions.csv"])
    return table


def pairs(old,new):
    before,after = [list(csv.DictReader(io.StringIO(v.decode("utf-8-sig")))) for v in (old,new)]
    need(len(before)==len(after)==5)
    fields = ["verified_low_modes","depth2_matches","DeltaS_J","DeltaS_T","scale_ratio","flags"]
    comp = [["N",*[title+"_"+k for title in ("original","filtered") for k in fields]]]
    view = []
    for n,(x,y) in enumerate(zip(before,after),3):
        need(x["N"]==y["N"]==str(n))
        comp.append([n,*[obj[k] for obj in (x,y) for k in fields]])
        row = [n]
        for obj in (x,y):
            need(obj["verified_low_modes"]==str(not obj["flags"]))
            row += ["通过" if not obj["flags"] else "未通过",
                    *[f(obj[k] or None,7) for k in fields[2:5]]]
        view.append(row)
    doc = [
        "# S 的有限尺寸标度维数 · 附加量子数投影检验",
        "半填充，g = V₀ = 1。N 是每味轨道数。S 为总角动量 ℓ = 0、SO(5) 单态、粒子空穴偶扇区首个非真空态。"
        "s、j、t 是相对于同一改进真空的标量、守恒流和应力张量候选能隙。"
        "按 J 定标取 2s/j，按 T 定标取 3s/t，ρ = 2t/(3j)。两种估计都假设定标通道身份成立。"
        "未通过的维数保留供诊断，不能用于确认低态。下表两个版本均为深度对照。",
        markdown(["N","原低态","原 J","原 T","原 ρ","追加低态","追加 J","追加 T","追加 ρ"],view),
        "追加检验在原确定性结果发布之后提出，原结果完整保留。两次从相同的解析种子开始。"
        "追加检验用角动量与内部 Casimir 多项式在每一轮校正数值误差，直接用未修饰的 H 检验末态。"
        "对照端使用全中性基底对角化，单独生成谱，在试探端封存后比较。参考态未用作求解器输入。"
        "低态核对通过说明本次有限体系的能级和量子数满足预设判据。它不能确定无限尺寸维数，也不能确认共形初级态。",
        "核对条件和全部结果见 [control.md](control.md)、[完整比较表](comparison.csv) 与 [本批规则](plan.md)。"
        "original.csv 来自原归档。dimensions.csv、control.png 和 raw 仅对应追加组。"
        "本组使用显式多体基底，费用随尺寸指数增长。独立的 2.0.0 短深度求解器只在交叉核验时提供同深度根。",
        "![追加组的深度核验](control.png)"]
    return csv_data(comp),("\n\n".join(doc)+"\n").encode()


def publish(ticket):
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    need(re.fullmatch("filtered[1-9][0-9]*",ticket))
    dest,receipt = SCRATCH/ticket,HERE/(ticket+".json")
    need(not dest.exists() and not receipt.exists())
    plan = json.loads((HERE/"plan.json").read_bytes())
    tags = [k for k,v in plan["stages"].items() if "source" in v]
    need(len(tags)==3)
    paths = [HERE/name for name in ("plan.md","plan.json","campaign.py","check_order.py",
             "proof.py","bundle.py","filters.py","ladder.py","control_replay.py","publish_filtered.py")]
    paths += [OLD/k for k in ("control1.json","plan.md","publish_control.py","tower.md","tower.py",
                              "control_worker.py","control_audit.py")]
    paths += [HERE.parent/k for k in ("artifacts.py","block1.json")]
    paths += [ROOT/"so3_deep/validation"/k for k in ("neutral.py","independent.py","assess.py")]
    for stage in tags:
        paths.append(order(stage,live=True))
        paths.extend(HERE/k/(stage+ext) for k,ext in (("proofs",".json"),("reviews",".md"),("reviews",".json")))
    sources = source_hashes(ROOT,git,paths)
    files,rows,groups = {},[],[]
    for stage,ns in zip(tags,([3,4],[5,6],[7])):
        (key,text), = verify(stage,publish=True).items()
        raw = text.encode("ascii")
        proof = json.loads((HERE/"proofs"/(stage+".json")).read_bytes())
        need(digest(raw)==proof["jobs"][key]["sha256"])
        doc = json.loads(raw)
        group = doc["assessments"]
        need(doc["verified"] is True and doc["sizes"]==ns==[x["n"] for x in group])
        need(digest(canonical(group))==doc["calibration"]==proof["calibration"])
        files["raw/"+key+".json"] = raw
        groups.append(dict(stage=stage,sizes=ns,raw=key,calibration=doc["calibration"]))
        rows.extend(group)
    tables,main,detail = base.tables(rows,base.read_block("block1"))
    files.update(tables)
    files["quadrupoles.csv"] = base.quadrupoles(rows)
    files["tower.csv"] = csv_data(base.diagnostic_table(rows))
    files["tower.md"] = (OLD/"tower.md").read_bytes()
    files["plan.md"] = (HERE/"plan.md").read_bytes()
    files["baseline.md"] = (OLD/"plan.md").read_bytes()
    files.update(base.figures(rows))
    files["control.md"] = base.report(main,detail)
    files["original.csv"] = previous()
    files["comparison.csv"],files["README.md"] = pairs(files["original.csv"],files["dimensions.csv"])
    need(sources==source_hashes(ROOT,git,paths))
    value = bundle(dest,receipt,"Filtered-results.zip",sources,files,groups)
    print("FILTERED VERIFIED",ticket,len(rows),value)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("FILTERED REPORT BLOCKED")
