"""Report all contact measurements and sensitivity checks after cohort approval."""
import io
import json
import math
from pathlib import Path
import re
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
CAP=BASE/"capped"
sys.path.insert(0,str(HERE))
from campaign import ROOT,SCRATCH,git
from proof import verify
sys.path.insert(0,str(BASE))
from artifacts import bundle,canonical,csv_data,digest,f,markdown,need,source_hashes

GAPS="vacuum s j t DeltaS_J DeltaS_T ratio".split()
SIGNAL="mean connected_sq connected r0_over_connected m weight multiplicity cluster_weight point".split()
BAD={"NO_S","NEGATIVE_CONNECTED","NO_NORM","NO_TRANSITION","NONPOSITIVE","VACUUM_CLUSTER","S_CLUSTER"}
CUTS=(1.e-8,1.e-7,1.e-9)


def approved():
    rec=json.loads((CAP/"capped1.json").read_bytes())
    need(rec["ticket"]=="capped1" and rec["archive"]=="Capped-results.zip")
    data=(ROOT/"scratch/so3_capped/capped1"/rec["archive"]).read_bytes()
    need(digest(data)==rec["sha256"])
    studies={}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        meta=z.read("sources.json")
        need(digest(meta)==rec["sources"])
        spec=json.loads(meta)
        for g in spec["groups"]:
            doc=z.read("raw/"+g["raw"]+".json")
            need(digest(doc)==spec["files"]["raw/"+g["raw"]+".json"])
            audit=json.loads(doc)
            need(audit["calibration"]==g["calibration"]==digest(canonical(audit["assessments"])))
            for v in audit["assessments"]:
                for run in v["runs"]:
                    i=(v["n"],run["leg"])
                    need(i not in studies)
                    studies[i]=run["studies"]
    need(sorted(studies)==[(n,i) for n in range(3,13) for i in range(2)])
    return studies


def changed(x,y):
    if x is None or y is None:
        return x is not y
    return abs(x-y)>=1.e-6*max(1.,abs(x),abs(y))


def make_table(items,original):
    header=(["N","leg","cut","depth",*GAPS,*["transformed_"+k for k in GAPS],*SIGNAL,
             "overlap_0","overlap_S","overlap_J","overlap_T","original_flags","contact_flags",
             "study_digest_match","original_difference","probe_sensitivity"])
    lines=[header]
    index={}
    for item in items:
        n=item["n"]
        need([r["leg"] for r in item["runs"]]==[0,1])
        baseline=item["runs"][0]["rows"]
        for run in item["runs"]:
            leg=run["leg"]
            ref=original[n,leg]
            need(run["study"]==digest(canonical(run["studies"])))
            exact=run["study"]==digest(canonical(ref))
            need(len(run["rows"])==24)
            for i,v in enumerate(run["rows"]):
                key=(n,leg,CUTS[i//8],i%8+1)
                need((v["n"],leg,v["cut"],v["depth"])==key and key not in index)
                c=v["contact"]
                a,b=v["original"],v["filtered"]
                need(a==run["studies"][i//8]["estimates"][i%8])
                old=ref[i//8]["estimates"][i%8]
                delta=[k for k in GAPS if changed(a[k],old[k])]
                if a["flags"]!=old["flags"]:
                    delta.append("flags")
                same=baseline[i%8]
                sens=[k for k in SIGNAL if changed(c[k],same["contact"][k])]
                sens.extend("transformed_"+k for k in GAPS if changed(b[k],same["filtered"][k]))
                if c["flags"]!=same["contact"]["flags"]:
                    sens.append("flags")
                def value(k,j):
                    cols=v["fidelity"][k]
                    return cols[j] if j<len(cols) else None
                line=[*key,*[a[k] for k in GAPS],*[b[k] for k in GAPS],*[c[k] for k in SIGNAL],
                      *[value(k,j) for k,j in zip("SSJT",(0,1,0,0))],
                      "|".join(a["flags"]),"|".join(c["flags"]),exact,"|".join(delta),"|".join(sens)]
                lines.append(line)
                index[key]=dict(zip(header,line))
    need(len(index)==480)
    return lines,index


def slopes(index):
    rows=[["Nlow","Nhigh","leg","cut","depth","point_slope","area_slope","orbital_slope",
           "low_flags","high_flags","eligible"]]
    summary={}
    for (n,i,cut,d),b in index.items():
        if n==3:
            continue
        a=index[n-1,i,cut,d]
        flags=[v["contact_flags"] for v in (a,b)]
        ok=not any(BAD.intersection(z.split("|")) for z in flags)
        values=[None]*3
        if ok:
            need(min(a["m"],b["m"],a["connected"],b["connected"])>1.e-12)
            def estim(x,y,r):
                return -2*math.log(y/x)/math.log(r)
            values=[estim(a["point"],b["point"],(n-1)/(n-2)),
                    estim(a["m"]/(n-2),b["m"]/(n-1),(n-1)/(n-2)),
                    estim(a["m"]/(n-1),b["m"]/n,n/(n-1))]
        rows.append([n-1,n,i,cut,d,*values,*flags,ok])
        if i==0 and cut==CUTS[0] and d==8:
            summary[n]=values
    need(len(rows)==433)
    return rows,summary


def report(index,adj):
    first=[]
    second=[]
    for n in range(3,13):
        r=dict(index[n,0,CUTS[0],8])
        r["overlap_S"]=index[n,0,CUTS[0],7]["overlap_S"]
        fmt=lambda keys:[f(r[k],7) for k in keys.split()]
        first.append([n,*fmt("m connected weight cluster_weight r0_over_connected overlap_S"),
                      r["contact_flags"].replace("|",", ") or "—"])
        second.append([n,*fmt("DeltaS_J transformed_DeltaS_J DeltaS_T transformed_DeltaS_T"),
                       *[f(v,6) for v in adj.get(n,[None]*3)]])
    lines=[
        "# S 算符的跃迁与定标灵敏性",
        "半填充，g = V₀ = 1。N 为每味轨道数。主显示固定为 2.1.0 第一套求和、第八层、重叠相对阈值 10⁻⁸。"
        "本试验在 2.1.0 物理结果读出前提出。接触算符的测量作业只接受解析种子。"
        "核验端在测量密封后读取已核准的同尺寸试探原始矩阵，重新求根。"
        "完整对角化参考、历史蒙卡、已知维数和其他结果均未作为试探输入。",
        "## 首个非真空标量态与接触算符",
        "V = −∂H/∂g 为调节耦合的配对算符。去掉真空分量后，其作用于真空的向量长为 b。"
        "m 是该向量与 S 之间的跃迁绝对值，w = m²/b²。r₀ 为真空的完整能量残差。"
        "最后一项重叠给出同一阈值下第七层与第八层标量激发态重叠的模方。",
        markdown(["N","m","b","w","整簇 w","r₀/b","重叠²","诊断"],first),
        "## 两项补充检查",
        "标尺分别使用同真空的 2s/j 和 3s/t。变换列使用解析上界下的平方根变换，只改变试探空间。"
        "原始和变换后的能量分别具有变分意义，两者的差无法界定能隙或维数误差。"
        "点值、面积与轨道三列是同一微观跃迁在相邻两个球上的条件有效斜率。"
        "其归一化不同。首球、缺根、零信号或未分辨的首根簇不报斜率。",
        markdown(["N","主 J","变换 J","主 T","变换 T","点值","面积","轨道"],second),
        "绝对跃迁和连通谱权重表征不同物理量。试探方向已经含有配对激发，因而权重可能有变分偏好。"
        "相邻斜率会放大有限尺寸效应与真空误差。三种斜率都不能代替能隙定标或用于确定连续极限。"
        "没有统计抽样和拟合。详见 [plan.md](plan.md) 和[物理审查](reviews/physics.md)。",
        "[全部矩阵元和定标](response.csv)保留 480 行独立配置。每个重叠模方均参照相同求和下的主阈值第八层。"
        "[相邻尺寸](adjacent.csv)保留 432 行。[矩阵比较](comparison.csv)列出两种外层算符和小球显式对照。"
        "原始矩阵和根见 raw，运动学和测量规定见 plan.md。重算所用原始 H 矩阵来自另行签核的 Capped-results.zip。"]
    return ("\n\n".join(lines)+"\n").encode()


def publish(ticket):
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    need(re.fullmatch(r"response[1-9][0-9]*",ticket))
    dest,receipt=SCRATCH/ticket,HERE/(ticket+".json")
    need(not dest.exists() and not receipt.exists())
    plan=json.loads((HERE/"plan.json").read_bytes())
    stages=plan["stages"]
    tags=[name for name,entry in stages.items() if "source" in entry]
    need(len(tags)==4)
    paths=[BASE/"artifacts.py",CAP/"capped1.json",CAP/"reviews/verified-capped1.md"]
    paths.extend(HERE/name for name in ("plan.md","plan.json","native1.json","build.py","reviews/physics.md",
        "publish_response.py","verify_release.py","replay_spectrum.py","proof.py","bundle.py","campaign.py"))
    paths.extend(ROOT/key for key in sorted({k for group in plan["modules"].values() for k in group}))
    files={}
    for k in ("plan.json","plan.md","native1.json","reviews/physics.md"):
        files[k]=(HERE/k).read_bytes()
    for tag in tags:
        s=stages[tag]
        for key in (tag,s["source"]):
            paths.append(HERE/"records"/(key+".json"))
        for k,ext in (("proofs",".json"),("reviews",".json"),("reviews",".md")):
            paths.append(HERE/k/(tag+ext))
        paths.append(CAP/"proofs"/(s["anchor"]+".json"))
    sources=source_hashes(ROOT,git,paths)
    rows,groups=[],[]
    tests=[["N","entry","count","absolute","scaled"]]
    for tag,ns in zip(tags,([3,4],[5,6],[7,8],[9,10,11,12])):
        outputs=verify(tag,publish=True)
        proof=json.loads((HERE/"proofs"/(tag+".json")).read_bytes())
        key,=stages[tag]["jobs"]
        master=json.loads((CAP/"proofs"/(stages[tag]["anchor"]+".json")).read_bytes())
        anchors=stages[tag]["jobs"][key]["cases"]["anchors"]
        need(set(outputs)==set(proof["jobs"]))
        hashes={k:master["jobs"][k]["sha256"] for k in anchors}
        for label,text in outputs.items():
            raw=text.encode("ascii")
            need(digest(raw)==proof["jobs"][label]["sha256"])
            files["raw/"+label+".json"]=raw
            if label!=key:
                hashes[label]=digest(raw)
        doc=json.loads(outputs[key])
        need(doc["verified"] is True and doc["inputs"]==hashes)
        group=doc["assessments"]
        need(doc["sizes"]==ns==[x["n"] for x in group])
        need(digest(canonical(group))==doc["calibration"]==proof["calibration"])
        for x in group:
            for name,y in sorted(x["tests"].items()):
                tests.append([x["n"],name,y["count"],y["absolute"],y["scaled"]])
        rows.extend(group)
        groups.append(dict(stage=tag,sizes=ns,raw=key,calibration=doc["calibration"]))
    table,index=make_table(rows,approved())
    pairs,adj=slopes(index)
    files.update({"response.csv":csv_data(table),"adjacent.csv":csv_data(pairs),
                  "comparison.csv":csv_data(tests),"README.md":report(index,adj)})
    need(sources==source_hashes(ROOT,git,paths))
    stamp=bundle(dest,receipt,"Response-results.zip",sources,files,groups)
    print("RESPONSE STAGED",ticket,len(rows),stamp)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("RESPONSE REPORT BLOCKED")
