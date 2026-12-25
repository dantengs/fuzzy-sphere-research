"""Release the blinded deterministic campaign, with all cuts and failed diagnostics."""
import csv
import io
import json
import math
from pathlib import Path
import re
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from campaign import ROOT, SCRATCH, git
from proof import verify
sys.path.insert(0,str(HERE.parent))
from artifacts import bundle, canonical, csv_data, digest, f, markdown, need, source_hashes
APP = ROOT/"so3_deep/capped"
sys.path.insert(0,str(APP))
import table

need(Path(table.__file__).resolve()==APP/"table.py")
EARLIER = [
    ("block1","deep","estimates.csv"),
    ("residual1","residual","residuals.csv"),
    ("scales1","scales","scales.csv")]


def pin(ticket,where,name):
    return (HERE.parent if where=="deep" else HERE.parent/where)/(ticket+".json")


def previous(spec):
    ticket,where,name=spec
    rec=json.loads(pin(*spec).read_bytes())
    need(rec["ticket"]==ticket and rec["archive"]==ticket[:-1].capitalize()+"-results.zip")
    buf=(ROOT/"scratch"/("so3_"+where)/ticket/rec["archive"]).read_bytes()
    need(digest(buf)==rec["sha256"])
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        meta=z.read("sources.json")
        raw=z.read(name)
        need(digest(meta)==rec["sources"] and digest(raw)==json.loads(meta)["files"][name])
    return raw


def depth_check(computed,earlier):
    data = [list(csv.DictReader(io.StringIO(v.decode("utf-8-sig")))) for v in earlier]
    block,residual,scales=data
    out = [["N","leg","root","field","depth2","prior","difference","tolerance","status"]]
    def check(n,leg,key,field,a,b,tol):
        if b=="" or a is None:
            out.append([n,leg,key,field,a,b,None,None,"PRIOR_MISSING" if b=="" else "NEW_MISSING"])
            return
        x,y=float(a),float(b)
        need(math.isfinite(x) and math.isfinite(y))
        limit=tol*max(1.,abs(y))
        out.append([n,leg,key,field,x,b,x-y,limit,"OK" if abs(x-y)<=limit else "MISMATCH"])
    for row in computed:
        n=row["n"]
        anchor,=[u for u in block if int(u["N"])==n and u["space"]=="shared2"]
        for leg in (0,1):
            case=row["runs"][leg]["studies"][0]
            need(case["cut"]==1.e-8)
            for key,i in (("S",0),("S",1),("J",0),("T",0)):
                roots=case["channels"][key][1]["roots"]
                r=roots[i] if i<len(roots) else {}
                candidates=(v for v in (residual if key=="S" else scales) if int(v["N"])==n
                            and (v["space"]=="shared2" if key=="S" else v["channel"]==key)
                            and v["index"]==str(i))
                prior,=candidates
                check(n,leg,key+str(i),"E",r.get("energy"),prior["E"],1.e-7)
                check(n,leg,key+str(i),"r2",r.get("width_sq"),prior["r2"],1.e-6)
            r=case["estimates"][1]
            for field,old in (("vacuum","vacuum"),("s","s"),("j","Jblock"),("t","Tblock"),
                              ("DeltaS_J","DeltaS_Jblock"),("DeltaS_T","DeltaS_Tblock")):
                check(n,leg,"shared",field,r[field],anchor[old],1.e-7)
    need(len(out)==281)
    return out


def diagnostics(items):
    detail=[["N","depth","sensitivity","J2","J8","T2","T8"]]
    tests=[["N","sector","comparison","field","count","absolute","scaled"]]
    summary=[]
    for entry in items:
        n=entry["n"]
        need(entry["explicit"]==(n<=6))
        need([r["leg"] for r in entry["runs"]]==[0,1] and len(entry["sensitivity"])==8)
        primary=entry["runs"][0]["studies"][0]
        need(primary["cut"]==1.e-8)
        initial,last=[primary["estimates"][i] for i in (1,7)]
        pairs=[r[name] for name in ("DeltaS_J","DeltaS_T") for r in (initial,last)]
        for d,flags in enumerate(entry["sensitivity"],1):
            detail.append([n,d,"|".join(flags),*pairs])
        labels=list(last["flags"])
        if entry["sensitivity"][7]:
            labels.append("SENSITIVE")
        summary.append([n,*[f(x,7) for x in pairs],f(last["ratio"],6),", ".join(labels) or "—"])
        for key in "SJT":
            comparisons=entry["comparisons"][key]
            need(set(comparisons)==({"stencil","complete","other_complete"} if n<=6 else {"stencil"}))
            for method,stats in comparisons.items():
                for name in ("lengths","G","B","K"):
                    v=stats[name]
                    tests.append([n,key,method,name,v["count"],v["absolute"],v["scaled"]])
    return csv_data(detail),csv_data(tests),summary


def gap_checks(items):
    """Supplementary gap sensitivity requested by the sealed pc1 audit."""
    out=[["N","depth","leg","cut","gap","primary","other","difference","status"]]
    for row in items:
        base=row["runs"][0]["studies"][0]["estimates"]
        for leg in row["runs"]:
            for trial in leg["studies"]:
                if leg["leg"]==0 and trial["cut"]==1.e-8:
                    continue
                for x,y in zip(base,trial["estimates"]):
                    for key in ("s","j","t"):
                        a,b=x[key],y[key]
                        if a is None or b is None:
                            delta=None
                            status="BOTH_MISSING" if a is b else "MISSING"
                        else:
                            delta=b-a
                            status="SENSITIVE" if abs(delta)>=1.e-6*max(1.,abs(a),abs(b)) else "STABLE"
                        out.append([row["n"],x["depth"],leg["leg"],trial["cut"],key,a,b,delta,status])
    need(len(out)==1201)
    return csv_data(out)


def report(summary,control):
    absent=sum(x[-1]=="PRIOR_MISSING" for x in control[1:])
    changed=sum(x[-1] in ("MISMATCH","NEW_MISSING") for x in control[1:])
    lines=[
        "# 2.1.0 · 受限极点下的 S 标度维数",
        "N 为每味轨道数，半填充且 g = V₀ = 1。S 是总角动量 0、内部 SO(5) 单态、粒子空穴偶的首个非真空候选态。"
        "J 与 T 分别表示守恒流和应力张量候选态。以相同层数的同一个最低标量根作真空，"
        "设 s、j、t 为三条能隙。若保护维数适用，则 ΔS(J) = 2s/j，ΔS(T) = 3s/t，能量单位比 ρ = 2t/(3j)。",
        "下表给出第一套求和和相对阈值 10⁻⁸ 的全部尺寸。第 8 层为预设主行。"
        "第 2 层是旧版同真空的比较点。SENSITIVE 表示切换阈值或求和方式改变了秩，或有量超过预设差异阈值。"
        "记录无标记仅表示这些程序内检查没有报警。",
        markdown(["N","J 第 2 层","J 第 8 层","T 第 2 层","T 第 8 层","ρ 第 8 层","第 8 层标记"],summary),
        "旧版独立重算使用 shared2 和 Jblock、Tblock。低秩导致的空栏保留。"
        f"按两个求和方案和逐项计数，旧表缺失 {absent} 项，新表缺失或不一致 {changed} 项。"
        "具体条目见 [depth2.csv](depth2.csv)。新表报告所有实际存在的绝对根，包括旧版标尺未满足两列独立条件的情况。",
        "这是事后追加的确定性变分实验，无蒙卡样本或统计标准误。"
        "截断只在构造试探列时使用。能量残差平方 r2 以完整哈密顿量计算，负值保留并标注。"
        "加深后的漂移、标尺差异和相对残差用于评估系统误差，均不能单独作为误差区间。"
        "N ≤ 6 时逐项核对显式多体矩阵，更大 N 只核对两套共享内核的轨道求和及代数重建。"
        "这些检查不能证明已获得精确低态、共形初级态或无限尺寸极限。",
        "主、副求和的三种阈值和所有深度见 [dimensions.csv](dimensions.csv)、[alternate.csv](alternate.csv)。"
        "对照变化见 [sensitivity.csv](sensitivity.csv)，每项矩阵误差见 [comparisons.csv](comparisons.csv)。"
        "首批独立技术审查建议追加三条原始能隙的直接比较，见 [gaps.csv](gaps.csv)。此项不改变原标记。"
        "raw 保存所有原始矩阵和逐根复算，earlier 保存已核准的旧表摘录，evidence 保存各批的证明和独立签核。"
        "完整文件摘要位于 sources.json。另见 [判据](plan.md) 和 [定义](THEORY.md)。"]
    return ("\n\n".join(lines)+"\n").encode("utf-8")


def publish(ticket):
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    need(re.fullmatch(r"capped[1-9][0-9]*",ticket))
    dest,receipt=SCRATCH/ticket,HERE/(ticket+".json")
    need(not dest.exists() and not receipt.exists())
    plan=json.loads((HERE/"plan.json").read_bytes())
    tags=[k for k,v in plan["stages"].items() if "source" in v]
    need(len(tags)==4)
    paths=[HERE/k for k in ("campaign.py","bundle.py","proof.py","plan.json","native3.json",
                           "plan.md","design.md","reviews/physics.md","reviews/abi.json",
                           "reviews/native2.md","publish_capped.py","verify_release.py")]
    paths += [ROOT/p for p in sorted({p for group in plan["modules"].values() for p in group})]
    paths += [pin(*spec) for spec in EARLIER]
    paths += [HERE.parent/"artifacts.py",APP/"THEORY.md",APP/"table.py",APP/"run.py",APP/"README.md"]
    evidence=[]
    for tag in tags:
        jobs=plan["stages"][tag]
        for name in (tag,jobs["source"]):
            evidence.append(HERE/"records"/(name+".json"))
        evidence.extend(HERE/folder/(tag+suffix) for folder,suffix in [
            ("proofs",".json"),("reviews",".md"),("reviews",".json")])
    paths+=evidence
    sources=source_hashes(ROOT,git,paths)
    files={"evidence/"+p.relative_to(HERE).as_posix():p.read_bytes() for p in evidence}
    for name in ("plan.md","plan.json","design.md","native3.json","reviews/physics.md","reviews/native2.md"):
        files[name]=(HERE/name).read_bytes()
    files["THEORY.md"]=(APP/"THEORY.md").read_bytes()
    groups,items=[],[]
    for tag,ns in zip(tags,([3,4],[5,6],[7,8],[9,10,11,12])):
        raw=verify(tag,publish=True)
        proof=json.loads((HERE/"proofs"/(tag+".json")).read_bytes())
        key,=plan["stages"][tag]["jobs"]
        need(set(raw)==set(proof["jobs"]))
        for label,data in raw.items():
            path="raw/"+label+".json"
            need(path not in files and digest(data.encode("ascii"))==proof["jobs"][label]["sha256"])
            files[path]=data.encode("ascii")
        audit=json.loads(raw[key])
        members=audit["assessments"]
        need(audit["verified"] is True and audit["sizes"]==ns==[r["n"] for r in members])
        need(audit["calibration"]==proof["calibration"]==digest(canonical(members)))
        need(audit["inputs"]=={k:digest(v.encode("ascii")) for k,v in raw.items() if k!=key})
        groups.append(dict(stage=tag,sizes=ns,raw=key,calibration=audit["calibration"]))
        items.extend(members)
    need([r["n"] for r in items]==list(range(3,13)))
    for i,name in enumerate(["dimensions.csv","alternate.csv"]):
        files[name]=table.estimates((r["n"],r["runs"][i]["studies"]) for r in items)
    files["sensitivity.csv"],files["comparisons.csv"],summary=diagnostics(items)
    files["gaps.csv"]=gap_checks(items)
    # Only the readout has access to the earlier, already released inputs.
    previous_tables=[previous(spec) for spec in EARLIER]
    for (ticket0,where,name),data in zip(EARLIER,previous_tables):
        files["earlier/"+name]=data
    control=depth_check(items,previous_tables)
    files["depth2.csv"]=csv_data(control)
    files["README.md"]=report(summary,control)
    need(sources==source_hashes(ROOT,git,paths))
    stamp=bundle(dest,receipt,"Capped-results.zip",sources,files,groups)
    print("CAPPED VERIFIED",ticket,len(items),stamp)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("CAPPED REPORT BLOCKED")
