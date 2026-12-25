"""Compare sealed products, with independent draw, operator and spectral replay."""
from hashlib import sha256
from pathlib import Path
import json
import os
os.environ["OPENBLAS_CORETYPE"]="Haswell"
import numpy as np
from estimator import estimate
from evaluate import evaluate
from replay import replay


def require(ok):
    if not ok:
        raise ValueError("invalid audit input")


def canon(x):
    return json.dumps(x, allow_nan=False, separators=(",",":"), sort_keys=True).encode("ascii")


def digest(b):
    return sha256(b).hexdigest()


def run(label, inputs, out):
    case=json.loads(Path(__file__).with_name("cases.json").read_bytes())
    require(__debug__ and case["sizes"]==[4,5,6,7,8] and set(inputs)==set(case["inputs"]))
    require(set(inputs)=={"ib"+k+str(n) for n in case["sizes"] for k in "str"})
    rows,hashes,measurements=[],{},{}
    for n in case["sizes"]:
        data,docs={},{}
        for k,kind in zip("str",("sample","sum","reference")):
            name="ib"+k+str(n)
            raw=(inputs[name]/"result.json").read_bytes()
            doc=json.loads(raw)
            require(doc["case"]==case["inputs"][name]==dict(kind=kind,sizes=[n]))
            require(doc["label"]==name and doc["schema"]=="ising/2")
            require(set(doc)=={"schema","case","label","rows","measurements"})
            path=inputs[name]/"raw.npz"
            require(digest(path.read_bytes())==doc["measurements"])
            hashes[name],measurements[name]=digest(raw),doc["measurements"]
            if k!="r":
                docs[k],=doc["rows"]
                require(docs[k]["n"]==n)
            else:
                require(doc["rows"]==[])
            with np.load(path,allow_pickle=False) as a:
                require(len(set(a.files))==len(a.files))
                data[k]={x:a[x] for x in a.files}
                require(all(np.isfinite(a0).all() for a0 in data[k].values()))
        obs={k:data["s"][k] for k in ("b"+str(d)+str(c) for d in range(2) for c in range(3))}
        mc=estimate(obs)
        ref=replay(n,data["s"],data["t"],data["r"],docs["s"],docs["t"])
        decisions=evaluate(obs,mc,docs["t"],ref)
        rows.append(dict(n=n,sample=docs["s"],total=docs["t"],mc=mc,ed=ref,acceptance=decisions))
    audit=dict(schema="ising-audit/2",inputs=hashes,measurements=measurements,
               checks=case["checks"],sizes=case["sizes"],verified=True,
               calibration=digest(canon(rows)),assessments=rows)
    with (out/"audit.json").open("xb") as fp:
        fp.write(canon(audit)+b"\n")
