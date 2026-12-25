"""Check the committed digest-bound PP1 tables and curve source data.

Run with a standalone repository root as the only argument.
"""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys

folder = Path(__file__).resolve().parent
src = Path(sys.argv[1])/"docs"
main = (src/"physical_results.md").read_text(encoding="utf8")
methods = (src/"physical_methods.md").read_text(encoding="utf8")
data = folder/"results"
R="fb514674995e07224fe67e39ce7a99a73b149140e488b7e3023594e5775cfc0b"
L="801d6129459ecbd8b74543a52832043b661224f24664056699b61acabc09f0c1"
digest=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
read=lambda path:json.loads(path.read_bytes())
def require(a,b):
    if a!=b:
        raise ValueError(f"{a} != {b}")

require(digest(data/"report.json"),R)
require(digest(folder/"legacy"/"checks.json"),L)
results=read(data/"report.json")
require(digest(folder/"plan.json"),results["plan"])
require(digest(folder/"seal.json"),results["seal"])
require(digest(folder/"supplement.json"),"7f077e543634e44c523568dbc4054c53362b2f457cae365a73058d955c627014")
require(R in main,True)
for f,h in read(data/"report.json")["files"].items():
    require(digest(data/f),h)
require(digest(data/"summary.csv") in methods,True)
case=lambda n,ch:read(data/f"n{n}_{ch}.json")
allrows=[s.strip("| ").split(" | ") for s in methods.splitlines() if s.startswith("| "+chr(96))]
fmt=lambda x:"--" if x is None else f"{x:.4f}"
def pair(z): return fmt(z['value'])+' / '+fmt(z['se'])
def fail(z): return f"{z['failed_boot']}/{z['failed_deletes']}"
with (data/"summary.csv").open(encoding="utf8") as f:
    lines=list(csv.DictReader(f))
require(len(lines),44)
require(len(allrows),len(lines))
for r,doc in zip(lines,allrows):
    m=r["method"]
    v=case(r["n"],r["channel"])["rows"][m]
    require(doc,[chr(96)+m+chr(96),pair(v["snr"]),fmt(v["retention"]["value"]),
                 pair(v["windows"][0]),pair(v["windows"][-1]),pair(v["drift"]),
                 fmt(v["rms"]["value"]),fail(v["snr"]),fail(v["drift"])])
def numbers(row):
    return [float(t) for t in re.findall(r"[-+]?\d+(?:\.\d+)?",row.replace("−","-"))]
def compare(row,expected,prec):
    require(numbers(row),[round(v,p) for v,p in zip(expected,prec)])
sections=main.split("## T 的能隙提取稳定性")
def tab(text):
    return [s for s in text.splitlines() if s.startswith(("| 8 |","| 12 |"))]
js=tab(sections[0])
ts=tab(sections[1].split("## 从算符几何")[0])
require((len(js),len(ts)),(4,10))
for i,n in enumerate((8,12)):
    j,t=(case(n,ch)["rows"] for ch in ("dJ","tensor_T"))
    for z,k in enumerate(("0","snr01")):
        y=j["snr0123"]["comparisons"][k]["log_snr_ratio"]
        compare(js[2*i+z].replace('J2','J'),[n,j[k]["snr"]["value"],j["snr0123"]["snr"]["value"],
                math.exp(y["value"]),*map(math.exp,y["ci_family"]),y["se"],y["jk"]],[0,2,2,3,3,3,3,3])
    for z,k in enumerate(("0","gevp01","gevp012")):
        r=t[k]
        a,b=r["windows"][0],r["windows"][-1]
        compare(ts[3*i+z],[n,int(k.replace("gevp","")),a["value"],a["se"],b["value"],b["se"],
                r["drift"]["value"],r["drift"]["se"],r["rms"]["value"]],[0,0,4,4,4,4,4,4,5])
    for z,k in enumerate(("0","gevp01")):
        y=t["gevp012"]["comparisons"][k]["reduction"]
        compare(ts[6+2*i+z],[n,int(k.replace("gevp","")),y["value"],*y["ci_family"],y["se"],y["jk"],
                t["gevp012"]["windows"][-1]["se"]/t[k]["windows"][-1]["se"]],[0,0,5,5,5,5,5,3])
    cost=read(data/f"n{n}_checks.json")
    effect=j["snr0123"]["comparisons"]["0"]["log_snr_ratio"]
    gain=math.exp(2*effect["value"])
    f=cost["cost_factor"]
    adj=[f*2/3*math.exp(2*q) for q in (effect["value"],*effect["ci_family"])]
    compare(tab(main.split("## 等成本比较")[1].split("## 核验")[0])[i],
            [n,cost["sample_s"]/3600,cost["replay_s"]/3600,f,gain,gain*f,*adj,*map(math.sqrt,adj)],
            [0,2,2,4,3,3,3,3,3,3,3,3])
manifest=read(folder/"figures"/"manifest.json")
legacy=read(folder/"legacy"/"checks.json")
for key in ("plan","seal"):
    require(legacy[key],results[key])
for row in legacy["rows"]:
    path=folder/"legacy"/("n%d-%04d-%s"%(row["n"],row["chain"],row["mode"]))
    require(digest(path/"report.json"),row["digest"])
    require(digest(path/"matrices.npz"),read(path/"report.json")["sha256"])
costlines=tab(main.split("### 实际新旧入口的复测")[1].split("## 核验")[0])
for i,n in enumerate((8,12)):
    records=[v for v in legacy["rows"] if v["n"]==n]
    require([v["mode"] for v in records],["legacy","physical","physical","legacy"])
    raw=[sum(x[k] for x in records if x["mode"]==mode)/2
         for k in ("wall_s","cpu_s") for mode in ("legacy","physical")]
    vals=numbers(costlines[i])
    require(len(vals),6)
    for a,b in zip(vals,[n,*raw,raw[1]/raw[0]]):
        require(abs(a-b)<=.0050001,True)
    require(abs(vals[-1]-raw[1]/raw[0])<=.0005001,True)
    geo=read(folder/"supplement.json")["diagnostics"][str(n)]
    resid=[100*z for k in ("dJ","tensor_T") for z in geo[k]["training"]["residual_squared"]]
    compare(tab(main.split("## 从算符几何")[1].split("## 等成本")[0])[i],[n,*resid],[0,2,2,2])
require(manifest["report"],R)
for k,h in manifest["files"].items(): require(digest(folder/"figures"/k),h)
with (folder/"figures"/"curves.csv").open(encoding="utf8") as f:
    points=list(csv.DictReader(f))
require(len(points),174)
for a in points:
    j=int(a["j"])
    b=case(a["n"],a["channel"])["rows"][a["method"]]
    require(float(a["tau"]),.08*j)
    if a["channel"]=="dJ":
        x=b["conditional_snr"][j]
        err=b["snr"]["se"] if j==8 else None
    else:
        z=b["windows"][j-3]
        x,err=z["value"],z["se"]
    require(float(a["value"]) if a["value"] else None,x)
    require(float(a["bootstrap_se"]) if a["bootstrap_se"] else None,err)
print(json.dumps(dict(report=R,method_rows=len(lines),primary_comparisons=8,
                      tensor_rows=6,cost_rows=2,curve_points=len(points),replays=8,
                      timing_rows=2,geometry_rows=2),indent=2))

