"""Release blinded small-shell convergence controls, with all failures visible."""
from math import isfinite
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
from check_order import check as check_order
from tower import diagnostic_table
from campaign import SCRATCH, ROOT, git
sys.path.insert(0,str(HERE.parent))
from artifacts import (bundle, canonical, chart, csv_data, digest, f,
                       markdown, need, pretty, source_hashes)

SECTORS = ("S","J","T")
DEPTHS = (1,2,4,8,12,16,24,32,48,64)


def read_block(ticket):
    need(re.fullmatch(r"block[1-9][0-9]*",ticket))
    path = HERE.parent/(ticket+".json")
    pin = json.loads(path.read_bytes())
    need(pin["archive"]=="Block-results.zip" and pin["ticket"]==ticket)
    location = ROOT/"scratch/so3_deep"/ticket/"Block-results.zip"
    need(digest(location.read_bytes())==pin["sha256"])
    combined = {}
    with zipfile.ZipFile(location) as z:
        need(z.testzip() is None and digest(z.read("sources.json"))==pin["sources"])
        meta = json.loads(z.read("sources.json"))
        need(sorted(z.namelist())==sorted([*meta["files"],"sources.json"]))
        for name,h in meta["files"].items():
            data = z.read(name)
            need(h==digest(data))
            if name.startswith("raw/"):
                doc = json.loads(data)
                kind = doc["case"]["kind"]
                need(kind in ("pole","anchor"))
                group = doc["rows"] if kind=="pole" else doc["document"]["points"]
                for obj in group:
                    n = obj["matrix"]["n"] if kind=="pole" else obj["n"]
                    entry = combined.setdefault(n,{})
                    need(kind not in entry)
                    entry[kind] = obj
    need(sorted(combined)==list(range(2,13)))
    return combined


def same_depth(a,material):
    """Compare actual ranks and absolute roots before subtracting vacua."""
    levels = material["pole"]["levels"]
    j = material["anchor"]["roots"]
    expected = {"S":levels["shared2"]["roots"],"T":levels["stress2"]["roots"],
                "J":j["J2"] or j["J1"]}
    report = []
    for key in SECTORS:
        phase = a["trial_paths"][key][1]
        need(phase["depth"]==2)
        target = list(map(float,expected[key]))
        need(len(target)>=1)
        missing = len(target)!=phase["label_rank"]
        # Match the lowest two scalar roots plus the lowest effective J and T.
        take = 2 if key=="S" else 1
        need(len(target)>=take and len(phase["roots"])>=take)
        for i in range(take):
            got = phase["roots"][i]
            err = abs(got-target[i])
            lim = 2.e-9*max(1.,abs(target[i]))
            report.append([a["n"],key,i,phase["actual"],phase["label_rank"],len(target),
                           got,target[i],err,lim,not missing and err<=lim])
    return report


def validate(a):
    need(a["verified_low_modes"]==(not a["flags"]))
    need(tuple(q["depth"] for q in a["path"])==DEPTHS)
    need(len(a["pre_rotation"])==len(a["replica"])==(a["basis"] if a["basis"]<=1024 else 48))
    need(set(a["trial_paths"])==set(a["replay"])==set(a["termination"])==set(SECTORS))
    for tag in SECTORS:
        checked = a["replay"][tag]
        t = a["termination"][tag]
        need(len(checked["blocks"])==t["completed"] and checked["blocks"][-1]==t["rank"])
        need(checked["basis_hash"]==t["basis_hash"] and all(x in a["flags"] for x in checked["flags"]))
    for i,row in enumerate(a["path"]):
        e = a["trial_paths"]["S"][i]["roots"]
        j = a["trial_paths"]["J"][i]["roots"][0]-e[0]
        t = a["trial_paths"]["T"][i]["roots"][0]-e[0]
        s = e[1]-e[0] if len(e)>1 else None
        need([e[0],s,j,t]==[row[k] for k in ("vacuum","s","j","t")])
        expected = [s/(j/2) if s is not None and j>0 else None,
                    s/(t/3) if s is not None and t>0 else None,
                    (t/3)/(j/2) if min(j,t)>0 else None]
        for key,x in zip(("DS_J","DS_T","ratio"),expected):
            y = row[key]
            if x is None:
                need(y is None)
            else:
                need(isfinite(y) and abs(x-y)<=2.e-14*max(1.,abs(x)))
        for k in SECTORS:
            phase = a["trial_paths"][k][i]
            need(phase["depth"]==row["depth"] and phase["actual"]==row["actual"][k]
                 ==min(DEPTHS[i],a["termination"][k]["completed"]))
            need(phase["label_rank"]>=len(phase["roots"]))
            if i:
                before = a["trial_paths"][k][i-1]
                need(before["label_rank"]<=phase["label_rank"])
                if before["actual"]==phase["actual"]:
                    need(before["label_rank"]==phase["label_rank"])
                    need(all(abs(x-y)<=1.e-9*max(1.,abs(x))
                             for x,y in zip(phase["roots"],before["roots"])))
    if a["verified_low_modes"]:
        for tag in SECTORS:
            q = a["diagnostics"][tag]
            need(q["residual"]<1.e-8 and q["discrepancy"]<1.e-7)
            need(q["closed"] or q["drift"] is not None and q["drift"]<1.e-8)
        for key in ("DS_J","DS_T","ratio"):
            cmp = a["crosscheck"][key]
            need(cmp["trial"]==a["path"][-1][key])
            need(abs(cmp["trial"]-cmp["reference"])<=1.e-6*max(1,abs(cmp["reference"])))
        ref = a["reference"]
        def energy(k,i):
            return ref["modes"][ref["indices"][k][i]]["E"]
        ground = energy("S",0)
        s,j,t = energy("S",1)-ground,energy("J",0)-ground,energy("T",0)-ground
        need(min(s,j,t)>0)
        for k,x in (("DS_J",2*s/j),("DS_T",3*s/t),("ratio",(t/3)/(j/2))):
            need(abs(a["crosscheck"][k]["reference"]-x)<1.e-12*max(1.,abs(x)))


def tables(assessments,block):
    primary = [["N","neutral_basis","verified_low_modes","flags","depth2_matches","s","j","t",
               "DeltaS_J","DeltaS_T","scale_ratio","dipole_status","dipole_dimension",
               "dipole_weight","dipole_leakage","covered_reference","covered_replica"]]
    path = [["N","requested","actual_S","actual_J","actual_T","rank_S","rank_J","rank_T",
             "vacuum","s","j","t","DeltaS_J","DeltaS_T","scale_ratio"]]
    diag = [["N","sector","completed","stop","rank","closure","recomputed_closure",
             "max_projector_difference","residual","drift","max_abs_reference_error",
             "connected_weight","connected_norm","connected_weight_reference","replay_flags",
             "drift_from","drift_to"]]
    match = [["N","sector","index","actual_depth","control_rank","block_rank","control_root",
              "block_root","abs_difference","tolerance","consistent"]]
    for a in assessments:
        n = a["n"]
        validate(a)
        checks = same_depth(a,block[n])
        match.extend(checks)
        for i,row in enumerate(a["path"]):
            path.append([n,row["depth"],*[row["actual"][k] for k in SECTORS],
                         *[a["trial_paths"][k][i]["label_rank"] for k in SECTORS],
                         *[row[k] for k in ("vacuum","s","j","t","DS_J","DS_T","ratio")]])
        end = a["path"][-1]
        p = a["dipole"]
        primary.append([n,a["basis"],a["verified_low_modes"],"|".join(a["flags"]),
                        all(x[-1] for x in checks),*[end[k] for k in ("s","j","t","DS_J","DS_T","ratio")],
                        p["status"],p["dimension"],p.get("weight"),p.get("leakage_ratio"),*a["coverage"]])
        for k in SECTORS:
            info = a["termination"][k]
            alt = a["replay"][k]
            q = a["diagnostics"].get(k,{})
            diag.append([n,k,info["completed"],info["termination"],info["rank"],info["closure_residual"],
                         alt["closure"],max(alt["projector_differences"]),
                         *[q.get(key) for key in ("residual","drift","discrepancy","connected")],
                         a["connected"][k]["norm"],a["crosscheck"].get(k,{}).get("reference"),
                         "|".join(alt["flags"]),*(q.get("drift_depths") or [None,None])])
    need([len(x) for x in (primary,path,diag,match)]==[6,51,16,21])
    return {"dimensions.csv":csv_data(primary),"depths.csv":csv_data(path),
            "diagnostics.csv":csv_data(diag),"cross-space.csv":csv_data(match)},primary,diag


def quadrupoles(rows):
    table = [["N","initial_norm_QH_plus_Qpair","norm_QH","norm_Qpair","norm_Qdensity",
              "inner_product","cosine","T_weight_full","T_weight_pair","reference_full","reference_pair"]]
    for r in rows:
        info = r["quadrupoles"]
        full,pair = r["connected"]["T"],r["connected"]["Tpair"]
        d = full["norm"]*pair["norm"]
        a = info["dot"]/d if d and full["weights"] and pair["weights"] else None
        need(0<=info["initial_defect"]<=1.e-10 and (a is None or abs(a)<=1+1.e-9))
        need(abs(full["norm"]**2+pair["norm"]**2+2*info["dot"]-info["density_norm"]**2)
             <=1.e-9*max(1,info["density_norm"]**2))
        def first(v):
            return v["weights"][0] if v["weights"] else None
        def other(k):
            ref = r["reference"]
            if not ref["indices"]["T"] or k not in ref["probes"]:
                need(not r["verified_low_modes"])
                return None
            wt = ref["probes"][k]["weights"]
            return wt[ref["indices"]["T"][0]] if wt else None
        table.append([r["n"],info["initial_defect"],full["norm"],pair["norm"],
                      info["density_norm"],info["dot"],a,first(full),first(pair),other("T"),other("Tpair")])
    return csv_data(table)


def report(main,diagnostics):
    rows,checks = [],[]
    for line in main[1:]:
        n,dim,verified,flags,matched,s,j,t,dj,dt,ratio = line[:11]
        rows.append([n,dim,"通过" if verified else "未通过","一致" if matched else "不一致",
                     *map(f,[dj,dt,ratio,s,j,t])])
    for line in diagnostics[1:]:
        n,key,depth,why,rank,closure,other,angle,res,drift,absolute,weight = line[:12]
        checks.append([n,key,depth,rank,why,*[f(v,4) for v in (closure,other,res,drift,absolute,weight)]])
    body = [
        "# S 的深度收敛和有限尺寸标度维数检验",
        "N 是每味轨道数，半填充，g = V₀ = 1。S 是总角动量 ℓ = 0、SO(5) 单态、偶宇称候选的首个激发。"
        "J 是 ℓ = 1 的伴随通道，T 是 ℓ = 2 的内部单态通道。s、j、t 都是相对于同一深度下最低标量根的能隙。",
        "在三维共形场论的球柱对应下，若候选 J、T 分别是守恒流和应力张量，"
        "可按受保护的维数 2 和 3 将能隙换算为 2s/j 和 3s/t。定义 ρ = (t/3)/(j/2)。"
        "两种标尺一致时 ρ = 1。归一化约定见 [Simmons-Duffin](https://arxiv.org/pdf/1602.07982#page=40)。",
        markdown(["N","中性基底维数","低态核对","深度 2 核对","Δ̂S(J)","Δ̂S(T)","ρ","s","j","t"],rows),
        "表中保留全部最终尝试。未通过的行只作诊断。低态核对涉及显式中性基底和独立对角化，"
        "数值来自解析种子建立的试探子空间。参考本征矢未参与构造或选根。"
        "深度 2 一列核对同一尺寸的两个标量根、J 与 T 的最低根和有效秩。"
        "此处统一改进真空的结果应与 V2 的 Jblock 和 Tblock 对照，分母不同于 V2 主表中的基准真空。"
        "退秩时只核对仍存在的根，不补造第二列。",
        "## 各通道的终止与残差",
        markdown(["N","通道","实际深度","原始秩","终止原因","闭合余量","独立复算","全 H 残差","末步变化","能级对照差","连通权重"],checks),
        "全 H 残差为归一化态的 ‖Hψ−Eψ‖，标量取两根中的最大值。能级对照差也取所需根中的最大值。"
        "末步变化比较最后两次实际扩展，证据不足用短横线。闭合余量和独立复算列以全空间 H 作用检验子空间是否封闭。"
        "连通权重是将微观算符作用在真空上，减去真空分量并归一化后，与该通道目标态重叠的模平方。"
        "J 的独立核查使用两个零权态的权重之和。",
        "## 未通过标记与数据",
        *[("- N = "+str(row[0])+"　"+(row[3].replace("|","、") or "无低态失败标记")+
           ("，二层空间不一致" if not row[4] else "")) for row in main[1:]],
        "dimensions.csv 还给出额外偶极检验。它只筛查疑似后裔，不能确定初级算符身份。"
        "各个深度见 depths.csv，交集核查见 cross-space.csv，完整误差、实际停止、权重和投影比较见 diagnostics.csv。"
        "quadrupoles.csv 区分完整能量密度四极矩和配对四极矩。在初始满壳层上两者相差负号，"
        "改进真空上的实际作用和权重分别实算。表中的 T 连通权重使用完整能量密度定义。"
        "tower.csv 用全部已存偶极投影给出偏离一级后裔能量的数值下限，见 tower.md。"
        "raw 中保留试探根、两次独立参考谱与全部诊断，向量保存在加密作业中。",
        "## 解读限制",
        "小尺寸对照显式使用指数规模的基底。中性参考端在 N = 3、4 计算全部本征值，其他尺寸核对最低 48 根，"
        "未完整的末簇不用于匹配。低能覆盖为数值检查，不严格排除漏掉的正交态。"
        "所有误差都是数值残差、有限投影偏差或定标差异，没有蒙卡标准误差。"
        "这些结果没有确定无限尺寸临界点或连续极限的 ΔS。",
    ]
    return ("\n\n".join(body)+"\n").encode()


def figures(rows):
    x = list(range(3,8))
    def pts(key,stage=-1,state=None):
        return [(r["n"],r["path"][stage][key] if state is None or r["verified_low_modes"]==state else None)
                for r in rows]
    ylabel = r"Conditional  $\widehat{\Delta}_S$"
    def panel(title,y,base,lines):
        return title,"Orbitals  N",y,x,base,lines
    panels = [
        panel("Final ratios by verification status",ylabel,False,
              [("J, pass",pts("DS_J",state=True)),("T, pass",pts("DS_T",state=True)),
               ("J, flagged",pts("DS_J",state=False)),("T, flagged",pts("DS_T",state=False))]),
        panel("Energy scales at the final depth",r"$(t/3)/(j/2)$",True,
              [("Verified",pts("ratio",state=True)),("Flagged",pts("ratio",state=False))]),
        panel("Current normalization by requested depth",ylabel,False,
              [(label,pts("DS_J",idx)) for label,idx in (("Final",-1),("8",3),("4",2),("2",1))]),
        panel("Stress normalization by requested depth",ylabel,False,
              [(label,pts("DS_T",idx)) for label,idx in (("Final",-1),("8",3),("4",2),("2",1))]),
    ]
    return chart("control",panels,"Singlet scalar    /    Small-shell convergence",
                 "Half filling   ·   g = 1   ·   Same vacuum for all three gaps   ·   Independent neutral-spectrum checks",
                 "Early closure can repeat a depth. Panels C and D include all attempts. Actual depths and flags are in the tables.")


def publish(ticket,block_ticket="block1"):
    need(re.fullmatch(r"control[1-9][0-9]*",ticket) and re.fullmatch(r"block[1-9][0-9]*",block_ticket))
    folder = SCRATCH/ticket
    receipt = HERE/(ticket+".json")
    need(not folder.exists() and not receipt.exists())
    paths = [HERE/k for k in ("publish_control.py","plan.md","plan.json","proof.py","campaign.py","tower.md","tower.py")]
    paths.extend(HERE.parent/k for k in ("artifacts.py","publication.md",block_ticket+".json"))
    stages = [s for s,item in json.loads((HERE/"plan.json").read_bytes())["stages"].items() if "source" in item]
    need(len(stages)==3)
    paths.append(HERE/"check_order.py")
    for stage in stages:
        paths.append(check_order(stage,live=True))
        paths.extend([HERE/"proofs"/(stage+".json"),HERE/"reviews"/(stage+".json"),HERE/"reviews"/(stage+".md")])
    primary = json.loads((HERE/"plan.json").read_bytes())["stages"][stages[0]]["source"]
    paths.extend([HERE/"proofs/quadrupoles.json",HERE/"repeat_control.py",HERE/"failures/cs_check6.json",
                  HERE/"records/cs6.json",HERE/"records"/(primary+".json")])
    sources = source_hashes(ROOT,git,paths)
    old = json.loads((HERE/"proofs/quadrupoles.json").read_bytes())
    first = json.loads((HERE/"records/cs6.json").read_bytes())
    fresh = json.loads((HERE/"records"/(primary+".json")).read_bytes())
    proof = json.loads((HERE/"proofs"/(stages[0]+".json")).read_bytes())
    need(old["unchanged"] is True and len(old["matched"])==4)
    need(first["jobs"].keys()==old["matched"].keys()==fresh["jobs"].keys())
    need(old["manifests"]==[first["manifest"],fresh["manifest"]])
    for name,obj in old["matched"].items():
        need(obj["original"]==obj["unaffected"] and obj["current"]==proof["jobs"][name]["sha256"])
        need(re.fullmatch("[a-f0-9]{64}",obj["vectors"]) and
             proof["jobs"][name]["receipt"]==fresh["jobs"][name]["receipt"])
    block = read_block(block_ticket)
    files,groups,rows = {},[],[]
    for stage,ns in zip(stages,([3,4],[5,6],[7])):
        data = verify(stage,publish=True)
        pin = json.loads((HERE/"proofs"/(stage+".json")).read_bytes())
        (key,text), = data.items()
        raw = text.encode("ascii")
        need(digest(raw)==pin["jobs"][key]["sha256"])
        files["raw/"+key+".json"] = raw
        doc = json.loads(raw)
        group = doc["assessments"]
        need(doc["verified"] is True and doc["sizes"]==ns==[r["n"] for r in group])
        need(digest(canonical(group))==doc["calibration"]==pin["calibration"])
        groups.append(dict(stage=stage,sizes=ns,raw=key,calibration=pin["calibration"]))
        rows.extend(group)
    csvs,main,detail = tables(rows,block)
    files.update(csvs)
    files["quadrupoles.csv"] = quadrupoles(rows)
    files["tower.csv"] = csv_data(diagnostic_table(rows))
    files["tower.md"] = (HERE/"tower.md").read_bytes()
    files["plan.md"] = (HERE/"plan.md").read_bytes()
    files.update(figures(rows))
    files["control.md"] = report(main,detail)
    need(source_hashes(ROOT,git,paths)==sources)
    value = bundle(folder,receipt,"Control-results.zip",sources,files,groups)
    print("CONTROL VERIFIED",ticket,len(rows),value)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("CONTROL REPORT BLOCKED")
