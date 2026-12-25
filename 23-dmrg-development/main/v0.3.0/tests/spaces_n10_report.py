"""Audit the finite, released n10-spaces-01 experiment. No production inputs."""
from collections import Counter
from hashlib import sha256
import gzip
import json
import os
from pathlib import Path

import numpy as np

from fsdmrg.run import atomic_json
from spin5_budget import analyze
from spin5_n10 import _load
from spin5_singlet import _restricted
from spin5_work import compare

BASE = Path("..")
JOBS = {1:(43897,43898,43899,43900,43901), 2:(43905,43906,43907,43908),
        4:(43912,43913,43914)}


def _rank(spec):
    # Freeze the equal-mixture ordering. For the joint stopping condition
    # require the actual loss for EACH root, not only its mean.
    qs, rows = zip(*((q,x) for q,p in spec.items() for x in p.T))
    w = np.array(rows)
    order = np.argsort(-w.mean(axis=1),kind="stable")
    tail = np.vstack([np.cumsum(w[order[::-1]],axis=0)[::-1],np.zeros((1,w.shape[1]))])
    rep = dict(loss_at_6000=tail[min(len(w),6000)].tolist())
    counts = {}
    for e in (1e-6,1e-8,1e-12):
        m = int(np.count_nonzero(tail.max(axis=1)>e))
        rep[str(e)] = dict(kept=m,loss=tail[m].tolist())
        counts[e] = Counter(qs[i] for i in order[:m])
    return rep,counts


def _spectrum(folder,name):
    with gzip.open(folder/(name+".json.gz"),"rt") as f:
        spec = {tuple(q):np.array(v) for q,v in json.load(f)}
    if not np.max(abs(sum(v.sum(axis=1) for v in spec.values())-1))<1e-10:
        raise ValueError("bad trace")
    return spec


def _weights(d):
    out = {}
    for key in ("window","cut"):
        summary = []
        for tol in d["support"]:
            summary.append({i:100*(np.asarray(rows)/np.array(d["residual"])[:,None])**2
                            for i,rows in tol[key].items()})
        worst = max(abs(x.sum(axis=1)-100).max() for s in summary for x in s.values())
        if worst>1e-8:
            raise ValueError("residual percentages failed closure")
        out[key] = {i:v.tolist() for i,v in summary[0].items()}
        out[key+"_max_change_pp"] = max(abs(s[i]-v).max() for s in summary
                                        for i,v in summary[0].items())
    return out


def main():
    job = os.environ["SLURM_JOB_ID"]
    folders, results, hashes = {}, {}, {}
    for version,nums in JOBS.items():
        directory = BASE/f"v{version}"
        fingerprint = sha256((directory/"inputs.sha256").read_bytes()).hexdigest()
        for j in nums:
            f, = directory.glob(f"*-{j}-*/report.json")
            folders[j] = f.parent
            d = results[j] = json.loads(f.read_text())
            if d["job"]!=str(j) or d["code"]!=fingerprint:
                raise ValueError("stale diagnostic")
            for r in d.get("support", []):
                limit = (16*np.finfo(float).eps*max(d["residual"]) if d["key"]=="aux"
                         else 1e-15)
                if not r["closure"]<=limit or not r["state_leak"]<=1e-10:
                    raise ValueError("residual decomposition failed tight closure audit")
            for p in sorted(f.parent.iterdir()):
                hashes[str(p.relative_to(BASE))] = sha256(p.read_bytes()).hexdigest()
    for k in ("work","sides"):
        if results[43905][k]!=results[43914][k]:
            raise ValueError("refactored twirl mismatch")
    rows = {j:_weights(results[j]) for j in (43897,43898,43899)}
    comparison = {}
    for j in (43905,43906,43907,43908,43912,43913):
        singlet = j in (43912,43913)
        sides, counts = {}, {}
        for side in "LR":
            y = _spectrum(folders[j],side if singlet else f"10-{side}-G")
            x = _restricted(y) if singlet else _spectrum(folders[j],f"10-{side}-AB")
            for name,spec in (("AB",x),("G",y)):
                sides[side+name],counts[side+name] = _rank(spec)
        work = {}
        if singlet:
            for e in counts["LG"]:
                work[str(e)] = compare(*(counts[k][e] for k in ("LAB","RAB","LG","RG")))
        comparison[j] = dict(sides=sides,projected_H=work)
    fit = {}
    for right in (False,True):
        name = "mix_right" if right else "mix_left"
        fit[name] = analyze(_load(folders[43897],name,10),roots=2,right=right)
    qa = {}
    for v in range(1,5):
        directory = BASE/f"v{v}"
        for p in sorted(directory.glob("space-*.out")):
            qa[p.stem] = p.read_text()
    report = dict(job=job,code=sha256(Path("inputs.sha256").read_bytes()).hexdigest(),
                  scope="N10-01 open diagnostics, never a new validation run",
                  component_order=["PP","QP","PQ","QQ"],residual_percent=rows,
                  per_root_budget=comparison,spectrum_only_control=fit,
                  raw=results,logs=qa,sha256=hashes)
    atomic_json(f"spaces-N10-{job}.json",report)
    print("audited",job,"reports",len(results),"artifacts",len(hashes))


if __name__=="__main__":
    main()
