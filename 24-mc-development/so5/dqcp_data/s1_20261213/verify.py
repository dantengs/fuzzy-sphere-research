"""Read-only Linux archive regression. No fitter, estimator or ED import."""
from pathlib import Path
from hashlib import sha256
import csv
import json
import numpy as np

root = Path(__file__).resolve().parent


def rows(file):
    with file.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


for name in ("observed","compare","bridge","overlap","paths","balance"):
    folder = root/name
    key = (root/(name+".sha")).read_text().strip()
    assert key==digest(folder/"report.json")== (folder/"COMPLETE").read_text()
    report = json.loads((folder/"report.json").read_bytes())
    for path,h in report["files"].items():
        assert digest(folder/path)==h
    print(name,key)

manifest = json.loads((root/"figure/manifest.json").read_bytes())
for path,h in manifest["files"].items():
    assert digest(root/"figure"/path)==h
assert manifest["inputs"]=={p:digest(root/k/p) for p,k in
                              (("compare.csv","compare"),("points.csv","bridge"))}
seal = json.loads((root/"seal.json").read_bytes())
assert digest(root/"plan.json")==seal["plan"]==(root/"plan.sha").read_text().strip()
assert digest(root/"seal.json")==(root/"seal.sha").read_text().strip()
assert sum(len(chain["attempts"]) for group in seal["chains"].values() for chain in group)==384

# Sum per-chain numerators directly in extended precision.
assert np.finfo(np.longdouble).eps<np.finfo(float).eps
data = rows(root/"compare/compare.csv")
assert len(data)==1254
worst = np.zeros(3)
count = 0
for key,info in json.loads((root/"observed/report.json").read_bytes())["arms"].items():
    subset = [x for x in data if all(x[k]==str(info[k]) for k in ("n","slices","mode"))]
    with np.load(root/"observed"/(key+".npz"),allow_pickle=False) as f:
        w = f["weight"].astype(np.longdouble)
        x = f["one"].astype(np.clongdouble)
        t = f["two"].astype(np.clongdouble)
    m = len(w)
    p = (w[:,:,None,None]*x).sum(1)
    b = (w[:,:,None,None,None]*t).sum(1)
    y = []
    for a in range(-1,m):
        use = np.arange(m)!=a
        mu = p[use].sum(0)/w[use].sum()
        raw = b[use].sum(0)/w[use].sum()
        y.append((raw-np.stack([np.outer(mu[16+j],mu[16-j]) for j in range(17)])).real)
    v = np.std(y[1:],axis=0)*np.sqrt(np.longdouble(m-1))
    for r in subset:
        if r["quantity"]!="connected":
            continue
        pos = int(r["j"]),int(r["k"])//2,int(r["l"])//2
        diff = abs(y[0][pos]-float(r["value"]))
        se = abs(v[pos]-float(r["se"]))
        worst[:2] = np.maximum(worst[:2],[diff,se])
        count += 1
    print(key,"max residual in units of chain standard error and count over 3",
          max(abs(float(a["z"])) for a in subset),sum(abs(float(a["z"]))>3 for a in subset))
assert count==306 and max(worst[:2])<1.e-10
print("independent extended precision connected/SE",count,worst[:2])
print("descriptive outliers, all categories; no new decisions")
for r in data:
    if abs(float(r['z']))>3:
        print(*(r[k] for k in ("n","slices","mode","quantity","j","k","l","z")))

prior = root.parent/"pp1_singlet_audit_20261213"
old = {(r["N"],r["slices"],r["k"],r["j"]):r for r in rows(prior/"results/points.csv")}
new = {(r["n"],r["slices"],r["k"],r["j"]):r for r in rows(root/"bridge/points.csv")
       if int(r["n"])>=8}
assert old.keys()==new.keys() and len(new)==340
for name in ("c","se","loo_min","loo_max","b3_b1"):
    err = max(abs(float(new[k][name])-float(v[name])) for k,v in old.items())
    print("historical regression",name,err)
    assert err < 1.e-9

overlaps = rows(root/"overlap/overlaps.csv")
previous = rows(prior/"replay/sensitivity.csv")
for a in previous:
    r = next(r for r in overlaps if r["kind"]=="previous" and
             all(r[k]==a[k] for k in ("n","k","j","chain")))
    assert r["record"]==a["record_zero_based"] and r["sha256"]==a["field_sha256"]
    p = new[a["n"],"384",a["k"],a["j"]]
    assert abs(float(p["shift_without_field"])-float(a["shift_if_removed"])) < 1.e-9
assert len(previous)==4
print("previous field identities and single-record shifts",len(previous))
print("all checks passed")
