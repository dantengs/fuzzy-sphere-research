from pathlib import Path
import json,tomllib,csv,ast
import numpy as np
out=Path(__file__).resolve().parent
root=out.parents[1]
files=[root/f"review/cov_n5_n9_20261012/evidence/new/N{i}/tune/selected_g.toml" for i in range(5,10)]
files += [root/p for p in ["review/n10_hiscalar_3334/results/hiscalar_3334/N10/tune/selected_g.toml","n11_complete_20261010/review/review_report.json","zhou_v0.0.5/receipts/completion_20261008/selected_g.json"]]
G={}
for i,p in enumerate(files,5):
    r=(tomllib if i<=10 else json).loads(p.read_text(encoding="utf-8-sig"))
    assert r.get("N",i)==i
    G[i]=r["g"]
with (root/"analysis/stress_norm_review/stress_leading_N5_N12_unit_I.csv").open(encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        print(r["N"],float(r["g"])-G[int(r["N"])])
# Reuse legacy definitions without executing its data loads or report writes.
src=root/"analysis/coupling_trend_20261008/analyze.py"
tree=ast.parse(src.read_text(encoding="utf8"))
tree.body=[s for s in tree.body if isinstance(s,ast.FunctionDef) and s.name=="fit" or isinstance(s,ast.Assign) and getattr(s.targets[0],"id","")=="MODELS"]
exec(compile(tree,str(src),"exec"))
MODELS["linear"]=lambda n:np.column_stack((n**0,n))
MODELS["extended"]=lambda n:np.column_stack((n**0,n,1/n,1/n**2))
with (out/"fit.csv").open("w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["model","first","last","target","prediction","prediction_minus_ED","train_rmse","coefficients"])
    for m in MODELS:
        for lo in (5,6,7,8):
            err=[]
            for t in range(10,21):
                hi=min(12,t-1)
                if hi-lo+1<=MODELS[m](np.ones(1)).shape[1]:continue
                a=fit(m,range(lo,hi+1),t)
                y=a["predicted"]
                e=y-G[t] if t<=12 else ""
                if e!="":err.append(e)
                w.writerow([m,lo,hi,t,y,e,a["residual_rmse"],a["coefficients"]])
                if m=="a+b*N+c/N":
                    assert abs(np.polyval(np.polyfit(np.arange(lo,hi+1),[i*G[i] for i in range(lo,hi+1)],2,w=1/np.arange(lo,hi+1)),t)/t-y)<1e-11
                if t==16 and (lo==5 or m in ("extended","a+b*N+c/N")):print(m,lo,np.round(err,7),y,a["coefficients"])
with (out/"ED.csv").open("w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["N","g","source"])
    for n,p in enumerate(files,5):w.writerow([n,G[n],p.relative_to(root)])
for t in range(12,21):
    a=fit("a+b*N+c/N",range(6,min(t,13)),t)
    print(t,a["predicted"],a["residual_rmse"])
print("even",np.polyval(np.polyfit([6,8,10],[6*G[6],8*G[8],10*G[10]],2),12)/12)
