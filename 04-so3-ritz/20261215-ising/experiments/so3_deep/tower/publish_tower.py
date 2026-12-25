"""Publish all direct moment diagnostics on approved analytic trial states."""
import csv
import io
import json
from math import pi, log, sqrt, isfinite
from pathlib import Path
import re
import subprocess
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE=Path(__file__).resolve().parent
F=HERE.parent/"filtered"
sys.path[:0]=[str(HERE),str(HERE.parent)]
from campaign import ROOT, SCRATCH, git
from proof import verify, approved
from artifacts import bundle, csv_data, digest, f, markdown, need, source_hashes

HEAD = ("N verified_low_modes flags extra_flags s j t DeltaS_J DeltaS_T "
        "connected_norm weight m_N m_check R f_point f_area f_volume "
        "amplitude_ok slope_point slope_area slope_volume "
        "norm_x norm_y vacuum_ratio a b dipole_ok "
        "eta_J epsilon_J commutator_J eta_T epsilon_T commutator_T").split()


def inputs():
    proof=json.loads((F/"filtered1.json").read_bytes())
    src=ROOT/"scratch/so3_filtered/filtered1/Filtered-results.zip"
    raw=src.read_bytes()
    need(proof["ticket"]=="filtered1" and proof["archive"]==src.name and digest(raw)==proof["sha256"])
    p=subprocess.run([sys.executable,"-I","-B","-S",str(F/"verify_release.py"),"filtered1"],
                     check=True,cwd=ROOT,timeout=240,capture_output=True)
    need(p.stdout.startswith(b"PASS ") and not p.stderr)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        info=z.read("sources.json")
        need(digest(info)==proof["sources"])
        meta=json.loads(info)
        rows=[]
        for group in meta["groups"]:
            filename="raw/"+group["raw"]+".json"
            b=z.read(filename)
            need(digest(b)==meta["files"][filename])
            rows.extend(json.loads(b)["assessments"])
    need([r["n"] for r in rows]==list(range(3,8)))
    return rows


def near(x,y):
    need(isfinite(x) and isfinite(y) and abs(x-y)<=1.e-9*max(1.,abs(x),abs(y)))


def convert(record,trial,old):
    n=record["n"]
    need(n==trial["n"] and trial["basis"]==record["basis"])
    ok=trial["verified_low_modes"]
    need(ok==(not trial["flags"]))
    E=record["energies"]
    for k in ("0","S","J","T"):
        label="S" if k=="0" else k
        need(E[k]==trial["trial_paths"][label][-1]["roots"][int(k=="S")])
    s,j,t=[E[k]-E["0"] for k in ("S","J","T")]
    for gap,label in zip((s,j,t),("s","j","t")):
        near(gap,trial["path"][-1][label])
    norm=trial["connected"]["S"]["norm"]
    wt=trial["connected"]["S"]["weights"]
    a,b=record["positive"],record["density"]
    m=a["amplitude"]
    for r in (a,b):
        near(norm,r["norm"])
        if wt is not None:
            near(r["amplitude"],norm*sqrt(wt[1]))
    x=record["flags"]
    valid=ok and not any(v.startswith(("AMPLITUDE","t_","0_","S_")) for v in x)
    ready=ok and not any(not v.startswith(("AMPLITUDE","t_")) for v in x)
    radius=sqrt((n-1)/2)
    area=2*pi*(n-1)
    local=m*n*n/(area*area*(2*n-1))
    fields=[local,m/area,m/n]
    dims=[None]*3
    if old:
        need(old["N"]==n-1)
        if valid and old["amplitude_ok"]:
            for i,k in enumerate(("f_point","f_area","f_volume")):
                radiusratio=radius/old["R"] if i<2 else sqrt(n/(n-1))
                dims[i]=-log(fields[i]/old[k])/log(radiusratio)
    response=a["response"] or {}
    unit=[(response.get(k) or {}).get(item)
          for k in ("J","T") for item in ("eta","epsilon","commutator")]
    vals=[n,ok,"|".join(trial["flags"]),"|".join(x),s,j,t,2*s/j if j>0 else None,
          3*s/t if t>0 else None,a["norm"],a["weight"],m,b["amplitude"],radius,
          *fields,valid,*dims,a["length"]["x"],a["length"]["y"],
          response.get("vacuum_ratio"),response.get("mean"),response.get("width"),ready,*unit]
    need(len(vals)==len(HEAD))
    return dict(zip(HEAD,vals))


def report(rows):
    def numbers(row,keys):
        return [f(row[k],7) for k in keys.split()]
    def mark(flag):
        return "通过" if flag else "保留"
    primary,secondary=[],[]
    for r in rows:
        primary.append([r["N"],mark(r["verified_low_modes"]),mark(r["dipole_ok"]),
                        *numbers(r,"DeltaS_J DeltaS_T vacuum_ratio a b eta_J eta_T epsilon_J epsilon_T")])
        secondary.append([r["N"],mark(r["amplitude_ok"]),
                          *numbers(r,"weight m_N f_point slope_point slope_area slope_volume")])
    lines=[
        "# 标量 S 的初级态与局域跃迁检查",
        "本次先在已封存的解析试探态上计算，再附上独立对照的低态验收。"
        "原结果不据此筛选或重定标。所有能量都来自同一微观 H，g = V₀ = 1，半填充。"
        "低态通过表示有限球上的检验通过。保留表示有标记，仅供诊断。短横线表示缺失。",
        "## 能量偶极对标量的作用",
        markdown(["N","低态","偶极数值","J 定标","T 定标","真空比","a","b","ηⱼ","ηₜ","εⱼ","εₜ"],primary),
        "用两种实现直接在完整中性基底计算。能量密度偶极的原始粒子空穴奇部为 O₁。"
        "真空比是 O₁ 在真空和 S 上作用的范数之比。ψ 是 O₁ 作用在 S 上的归一化向量。"
        "a 是 ψ 相对于 S 的平均能量，b 是能量标准差，均用 V₀ 作单位。"
        "以守恒流或应力张量候选给出一个能量单位 ω。"
        "η = ‖(H − Eₛ − ω)ψ‖/(2ω)，若只产生高一个单位的后裔，η 应为零。"
        "ε = ‖O₁(H − Eₛ)S‖/(2ω‖O₁ S‖)，用以约束试探态残差的影响。"
        "η 和 a、b 有恒等式，不能算成独立的多份证据。偶极数值通过只表示可以解释该诊断，"
        "不代表已确认初级态。显微算符混合、有限球和非临界都可能造成偏差。",
        "## 连通局域跃迁",
        markdown(["N","跃迁数值","谱权重","m_N","点值","点值斜率","固定离散耦合","轨道体积"],secondary),
        "m_N 是相互作用的调谐算符在真空和 S 间的跃迁绝对值。它等于连通范数乘上谱权重的平方根。"
        "磁长固定，R² = (N−1)/2，球面积 A = 4πR²。把离散配对通道还原为局域接触场，"
        "点值为 f_N = N² m_N / [A²(2N−1)]。最后三列分别从该点值、m_N/A、m_N/N 计算"
        "相邻两尺寸的负对数斜率，最后一列的半径按 √(N/2) 计算。"
        "只有相邻两行跃迁均通过才给斜率，曲率修正和算符混合会显著影响它们。"
        "这项比较不使用 J、T 能隙定标，仍受相同试探态和独立低态验收的制约。"
        "参见 [Hu 等补充材料](https://arxiv.org/pdf/2303.08844#page=6)。",
        "表内 J、T 定标为同一真空下的 2s/j 和 3s/t。小系统显式基底随 N 指数增长。"
        "此表不作无穷大拟合，也没有蒙特卡洛统计误差。diagnostics.csv 保留所有原标记及额外标记。"
        "raw 保存两套完整作用的标量矩和逐向量差的范数。定义与缺失规则见 plan.md。"]
    return ("\n\n".join(lines)+"\n").encode()


def publish(ticket):
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    need(re.fullmatch("tower[1-9][0-9]*",ticket))
    out=HERE/(ticket+".json")
    dest=SCRATCH/ticket
    need(not out.exists() and not dest.exists())
    stages=json.loads((HERE/"plan.json").read_bytes())["stages"]
    permissions={tag:approved(tag) for tag in stages}
    trial=inputs()
    files,groups,objects={},{},[]
    paths=[HERE/k for k in ("plan.md","plan.json","dipole.py","campaign.py","proof.py","bundle.py",
                           "moments.py","publish_tower.py")]
    paths+=[F/"verify_release.py",F/"filtered1.json",F/"reviews/verified-filtered1.md",HERE.parent/"artifacts.py"]
    for tag in stages:
        proof=permissions[tag]
        paths.extend(HERE/k/(tag+suffix) for k,suffix in
                     (("records",".json"),("proofs",".json"),("reviews",".md"),("reviews",".json")))
        raw=verify(tag,True).encode("ascii")
        need(digest(raw)==proof["meta"]["sha256"])
        files["raw/"+tag+".json"]=raw
        rows=json.loads(raw)["rows"]
        need([r["n"] for r in rows]==proof["sizes"])
        groups[tag]=dict(job=proof["job"],sizes=proof["sizes"],sha256=digest(raw))
        objects.extend(rows)
    need([r["n"] for r in objects]==list(range(3,8)))
    table=[]
    for x,y in zip(objects,trial):
        table.append(convert(x,y,table[-1] if table else None))
    files["diagnostics.csv"]=csv_data([HEAD]+[list(r.values()) for r in table])
    files["plan.md"]=(HERE/"plan.md").read_bytes()
    for name in ("matrixphysics.md","physics.md","ds1_pre.md","ds2_pre.md","ds3_pre.md"):
        review=HERE/"reviews"/name
        paths.append(review)
        files["reviews/"+name]=review.read_bytes()
    files["README.md"]=report(table)
    h=bundle(dest,out,"Dipole-results.zip",source_hashes(ROOT,git,paths),files,groups)
    print("TOWER VERIFIED",ticket,h)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("DIAGNOSTIC REPORT BLOCKED")
