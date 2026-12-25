"""Reconstruct the complete sealed V2 table without any prior comparison data."""
from decimal import Decimal as D, localcontext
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
sys.path.insert(0,str(HERE))
from proof import verify
from campaign import SCRATCH, ROOT, PARENT, git
from artifacts import bundle, canonical, chart, digest, f, markdown, need, pretty, source_hashes

sys.path.insert(0,str(ROOT))
from so3_deep.calibrate import calibration
from so3_deep.run import MARKS, SPACES, table

STAGES = (("bs_check4",range(2,6)),("bm_check1",range(6,9)),("bl_check1",range(9,13)))


def check_portable():
    def read(name):
        return json.loads((HERE/name).read_bytes())

    release = read("release2.json")
    need(release["version"]=="2.0.0" and release["ticket"]=="release2")
    prefix = "so3-spectrum-"+release["version"]
    archive = SCRATCH/"release2"/(prefix+".zip")
    need(digest(archive.read_bytes())==release["archive"])
    with zipfile.ZipFile(archive) as z:
        files = release["files"]
        need(z.testzip() is None and len(files)==28)
        need(sorted(z.namelist())==sorted(prefix+"/"+k for k in [*files,"SHA256SUMS"]))
        meta = z.read(prefix+"/SHA256SUMS")
        need(digest(meta)==release["metadata"])
        entries = [pair.split("  ",1) for pair in meta.decode("ascii").splitlines()]
        need(len(entries)==len(files) and {name:h for h,name in entries}==files)
        for name,h in files.items():
            need(digest(z.read(prefix+"/"+name))==h)
    for num,id_,scripts in ((1,"29683",["portable.sh","portable_check.py"]),
                            (2,"29718",["portable2.sh","portable_check2.py"])):
        label = "portable"+str(num)
        receipt = (HERE/(label+".json")).read_bytes()
        job = read(label+"_job.json")
        doc = json.loads(receipt)
        need(doc["schema"]=="so3-smoke/"+str(num) and doc["job"]==job["job"]==id_)
        need(doc["rows"]==20 and doc["commands"]==1+num and doc["entries"]==len(files)+1)
        need(doc["source"]==release["archive"] and digest(receipt)==job["receipt"])
        need(job["state"]=="COMPLETED" and job["exit_code"]=="0:0")
        need(job["against"]=="bs_check4" and job["directory"]==PARENT+"/"+label)
        need(job["cpus_per_task"]==1 and job["partition"]=="normal" and job["node"])
        need(job["source_order"]==scripts and job["sources"]==[digest((HERE/k).read_bytes()) for k in scripts])
        if num==2:
            need(doc["columns"]==24 and doc["overwrite_refused"] is True)
    repeat = read("proofs/repeat.json")
    evidence = read("proofs/bs_check4.json")
    need(repeat["same_jobs"] is True and repeat["exact_check"] is True and len(repeat["raw"])==5)
    need(repeat["double_cancellation_reproduced"] is True and evidence["roundoff"]>0)
    need(all(evidence["jobs"][k]["sha256"]==v for k,v in repeat["raw"].items()))
    approval = (HERE/"reviews/bs_check4.md").read_text(encoding="utf-8")
    for path in ("proofs/repeat.json","repeat.py","failures/bs_check3.json",
                 "failures/bs_check3_review.md","records/bs3.json","proofs/bs_check4.json"):
        need(path in approval and digest((HERE/path).read_bytes()) in approval)


def read_group(stage,sizes,files):
    payload = verify(stage,publish=True)
    proof = json.loads((HERE/"proofs"/(stage+".json")).read_bytes())
    poles,anchors = {},{}
    for label,stream in payload.items():
        data = stream.encode("ascii")
        need(digest(data)==proof["jobs"][label]["sha256"])
        files["raw/"+label+".json"] = data
        doc = json.loads(data)
        need(doc["label"]==label and doc["schema"]=="so3-block/2")
        kind = doc["case"]["kind"]
        if kind=="anchor":
            for row in doc["document"]["points"]:
                n = row["n"]
                need(n not in anchors)
                anchors[n] = row
        else:
            need(kind=="pole")
            for row in doc["rows"]:
                n = row["matrix"]["n"]
                need(n not in poles)
                poles[n] = row
    need(sorted(poles)==list(sizes)==sorted(anchors))
    reports = [calibration(n,poles[n]["levels"],anchors[n]) for n in sizes]
    need(digest(canonical(reports))==proof["calibration"])
    if stage=="bs_check4":
        info = json.loads((HERE/"portable1.json").read_bytes())
        need(info["hashes"]["calibration"]==proof["calibration"])
        need(digest(table(reports))==info["hashes"]["csv"])
        matrices = [{k:v for k,v in poles[n]["matrix"].items() if k!="n"} for n in sizes]
        need(digest(canonical(matrices))==info["hashes"]["matrices"])
        full = json.loads((HERE/"portable2.json").read_bytes())
        need(full["overwrite_refused"] and full["source"]==info["source"])
        for name in ("matrices","csv","calibration"):
            need(full["hashes"][name]==info["hashes"][name])
        for name,data in (("pole_rows",poles),("anchor_points",anchors)):
            need(digest(canonical([data[n] for n in sizes]))==full["hashes"][name])
    return reports,dict(stage=stage,sizes=list(sizes),raw=sorted(payload),
                        calibration=proof["calibration"])


def validate(raw,reports):
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    need(rows and list(rows[0])==["N","space","vacuum","s",*MARKS,
         *["DeltaS_"+k for k in MARKS],*["status_"+k for k in MARKS],
         "scale_T2_over_J2","scale_T1_over_J1"])
    need([(int(r["N"]),r["space"]) for r in rows]==
         [(n,name) for n in range(2,13) for name in SPACES])
    with localcontext() as ctx:
        ctx.prec = 80
        for row in rows:
            n = int(row["N"])
            orig = reports[n-2]["spaces"][row["space"]]
            need(row["vacuum"]==orig["vacuum"] and row["s"]==(orig["s"] or ""))
            for key in MARKS:
                need(row[key]==(orig["gaps"][key] or "") and
                     row["DeltaS_"+key]==(orig["dimensions"][key] or "") and
                     row["status_"+key]==orig["flags"][key])
                scale = D(row[key]) if row[key] else None
                state = ("MISSING_S" if not row["s"] else "MISSING_SCALE" if scale is None
                         else "NONPOSITIVE_SCALE" if scale<=0 else "CONDITIONAL")
                need(state==row["status_"+key])
                val = row["DeltaS_"+key]
                if state=="CONDITIONAL":
                    d = D(row["s"])*(2 if key[0]=="J" else 3)/scale
                    need(abs(D(val)-d)<D("1e-65")*max(1,abs(d)))
                else:
                    need(not val)
            for tag in ("1","2"):
                j,t = row["J"+tag],row["T"+tag]
                ratio = row["scale_T"+tag+"_over_J"+tag]
                need(ratio==(reports[n-2]["scales"]["T"+tag+"_over_J"+tag] or ""))
                if j and t and min(D(j),D(t))>0:
                    need(abs(D(ratio)-D(t)*2/(D(j)*3))<D("1e-65")*max(1,abs(D(ratio))))
                else:
                    need(not ratio)


def report(x):
    primary,extra = [],[]
    for row in x:
        n = row["n"]
        m = row["spaces"]
        main = m["shared2"]
        g,d = main["gaps"],main["dimensions"]
        primary.append([n,*map(f,[d["J2"],d["T2"],row["scales"]["T2_over_J2"],
                                 m["pair"]["dimensions"]["J2"],m["all2"]["dimensions"]["J2"],
                                 main["s"],g["J2"],g["T2"]])])
        extra.append([n,*map(f,[d["Jblock"],d["Tblock"],d["J1"],d["T1"],
                               m["shared1"]["dimensions"]["J2"],m["all1"]["dimensions"]["J2"]])])
    body = [
        "# S 的有限尺寸标度维数估计",
        "SO(3) Block Ritz 2.0.0　·　半填充　·　g = V₀ = 1　·　N 为轨道数",
        "S 指总角动量 ℓ = 0、内部 SO(5) 单态、偶宇称的首个非真空候选。"
        "在预先固定的 shared2 子空间取最低两根的差 s。这个子空间含解析真空 A、"
        "去掉迹与接触分量的独立标量探针，以及各列的一次 H 作用。"
        "N = 12 的主值和交叉值分别在下表第 2、3 列。",
        "三维共形场论的球柱对应给出能隙约为 (v/R)Δ。用守恒流 J 的维数 2 或应力张量 T 的维数 3 消去未知的 v/R。"
        "两种有限尺寸估计分别为 2s/j₂ 和 3s/t₂。j₂、t₂ 取相应二列问题最低能量减二列基准真空能量。"
        "取 ρ = (t₂/3)/(j₂/2) 检查两把能量标尺，二者相符时 ρ = 1。"
        "参考定义见 [Simmons-Duffin](https://arxiv.org/pdf/1602.07982#page=40)。",
        markdown(["N","Δ̂S(J₂)","Δ̂S(T₂)","ρ","pair(J₂)","all2(J₂)","s","j₂","t₂"],primary),
        "pair 只含 A 和 HA。all2 比 shared2 多保留接触方向的 H 像。"
        "N = 2 没有第二条独立标量根。N < 4 时 T 只有一列。短横线表示缺失或非正分母，"
        "完整原因和所有带符号的参照差见 estimates.csv。",
        "## 真空和投影深度的敏感性",
        "Jb、Tb 改用扩展标量空间的最低根作真空。J₁、T₁ 用各自的一列问题及一列基准真空。"
        "shared1 和 all1 分别省去 shared2 和 all2 的 H 像。",
        markdown(["N","Δ̂S(Jb)","Δ̂S(Tb)","Δ̂S(J₁)","Δ̂S(T₁)","shared1(J₂)","all1(J₂)"],extra),
        "## 证据边界",
        "以上是确定性试探空间的能量比。标尺偏差和空间变化反映系统敏感性，不能用作统计标准差。"
        "低根的变分上界不构成间距或维数的严格上界。没有假定 g = 1 恰在临界点，也未作无限尺寸外推。"
        "只有当低态身份、投影深度、有限尺寸和临界性得到控制，才能把能量比解释为连续极限的标度维数。",
        "raw 中 pole 作业的 matrix 给出精确有理数重叠 G 和哈密顿量 H，levels 保留全部根、系数与重叠。"
        "anchor 作业给出独立基准矩和根。sources.json 将每份原始文件和换算摘要绑定到各组的核验记录。"
        "每个尺寸都有不同轨道迹计算的复核，显式壳层矩阵核对限于 N ≤ 6。"
        "独立命令行包与原始交付在 N = 2 至 5 逐一核对矩阵及维数表摘要。",
    ]
    return ("\n\n".join(body)+"\n").encode()


def figures(reports):
    def series(name,key):
        return [(r["n"],r["spaces"][name]["dimensions"][key]) for r in reports]
    def other(k):
        return [(r["n"],r["scales"][k]) for r in reports]
    x = list(range(2,13))
    label = r"Conditional  $\widehat{\Delta}_S$"
    def panel(title,y,base,curves):
        return (title,"Orbitals  N",y,x,base,curves)
    panels = [
        panel("Scaling dimension by reference",label,False,
              [(r"$2s/j_2$",series("shared2","J2")),(r"$3s/t_2$",series("shared2","T2"))]),
        panel("Energy units from stress and current",r"$(t_d/3)/(j_d/2)$",True,
              [("Depth 2",other("T2_over_J2")),("Depth 1",other("T1_over_J1"))]),
        panel("Scalar trial spaces at fixed current scale",label,False,
              [(name,series(name,"J2")) for name in ("shared2","pair","all2")]),
        panel("Sensitivity to the reference vacuum",label,False,
              [("J, pair vacuum",series("shared2","J2")),("J, block vacuum",series("shared2","Jblock")),
               ("T, block vacuum",series("shared2","Tblock"))]),
    ]
    return chart("block",panels,"Singlet scalar    /    Finite-size estimates",
                 "Half filling   ·   g = 1   ·   Primary space: shared2   ·   Dotted marker: N = 12",
                 "Only defined ratios are shown. The CSV preserves missing scales and nonpositive gaps. No fit or continuum extrapolation.")


def publish(ticket):
    need(re.fullmatch(r"block[1-9][0-9]*",ticket))
    folder = SCRATCH/ticket
    receipt = HERE/(ticket+".json")
    need(not folder.exists() and not receipt.exists())
    paths = [HERE/k for k in ("publish_block.py","artifacts.py","portable1.json","portable1_job.json",
               "portable2.json","portable2_job.json","portable_check2.py","portable2.sh",
               "publication.md","plan.md","plan.json","proof.py","campaign.py","release2.json")]
    paths += [HERE/k for k in ("portable.sh","portable_check.py","proofs/repeat.json","repeat.py",
               "failures/bs_check3.json","failures/bs_check3_review.md","records/bs3.json")]
    paths += [ROOT/"so3_deep"/s for s in ("run.py","calibrate.py")]
    for stage,_ in STAGES:
        paths += [HERE/"proofs"/(stage+".json"),HERE/"reviews"/(stage+".json"),HERE/"reviews"/(stage+".md")]
    sources = source_hashes(ROOT,git,paths)
    check_portable()
    files,groups,rows = {},[],[]
    for stage,ns in STAGES:
        records,group = read_group(stage,ns,files)
        rows.extend(records)
        groups.append(group)
    need([r["n"] for r in rows]==list(range(2,13)))
    files["estimates.csv"] = table(rows)
    validate(files["estimates.csv"],rows)
    files["calibrations.json"] = pretty(rows)
    files["block.md"] = report(rows)
    files.update(figures(rows))
    need(sources==source_hashes(ROOT,git,paths))
    value = bundle(folder,receipt,"Block-results.zip",sources,files,groups)
    print("BLOCK VERIFIED",ticket,len(rows),value)


if __name__=="__main__":
    try:
        publish(sys.argv[1])
    except BaseException:
        sys.exit("BLOCK REPORT BLOCKED")
