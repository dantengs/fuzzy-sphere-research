"""Sealed comparison of contact insertions. No external reference spectra."""
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from independent import audit
from observe import observe
from reconstruct import inspect_study
from spectrum import study,unpack


CHECKS="anchor cluster contact density explicit fidelity flags fullspace metric pencil positivity projection sign".split()
REAL=np.longdouble


def need(ok):
    if not ok:
        raise ArithmeticError("operator verification")


def hash_json(x):
    return sha256(json.dumps(x,sort_keys=True,allow_nan=False,separators=(",",":")).encode()).hexdigest()


def psd(x):
    scale=max(1.,np.max(abs(x)))
    need(np.max(abs(x-x.T))<=1.e-9*scale)
    need(np.linalg.eigvalsh(np.array((x+x.T)/2,float))[0]>=-1.e-9*scale)


def difference(a,b,tol,mask=False):
    need(a.shape==b.shape)
    if mask:
        need(np.array_equal(a>1.e-9,b>1.e-9))
    diff=np.abs(a-b)
    scaled=np.max(diff/np.maximum(1.,np.maximum(abs(a),abs(b))))
    need(scaled<tol)
    return dict(count=int(a.size),absolute=float(diff.max()),scaled=float(scaled))


def decode(n,leg,r):
    b=8*((n-1)//2)
    names={"lengths","G","A","A2","AD"} if leg==1 else {"lengths","G","X","X2"}
    if leg=="explicit":
        need(n<=6 and set(r)==names|{"n"})
    else:
        need(set(r)==names|{"n","leg","library","counts","tail"} and set(r["tail"])==names)
        need(r["leg"]==leg and len(r["counts"])==7)
        need(all(type(k) is int and k>0 for k in r["counts"]))
        need(r["counts"][2:4]==[np.finfo(REAL).nmant+1,b] and r["counts"][2]>=64)
        need(r["counts"][6]>=r["counts"][0])
    need(r["n"]==n)
    matrices={}
    for key in sorted(names):
        main=np.array(r[key],dtype=REAL)
        low=np.array(r["tail"][key],dtype=REAL) if leg!="explicit" else np.zeros_like(main)
        value=main+low
        need(low.shape==main.shape==((b,) if key=="lengths" else (b,b)))
        need(np.isfinite(value).all() and np.array_equal(value.astype(float),main)
             and np.array_equal(value-main,low))
        if key not in ("lengths","AD"):
            need(np.max(abs(value-value.T))<=1.e-9*max(1.,np.max(abs(value))))
        matrices[key]=value
    dead=matrices["lengths"]<=1.e-9
    for k,m in matrices.items():
        if k!="lengths":
            need(not m[dead].any() and not m[:,dead].any())
    return matrices


def evaluate(n,probe,anchors):
    need(set(probe)==({0,1,"explicit"} if n<=6 else {0,1}))
    need(set(anchors)=={0,1} and all(set(t)==set("SJT") for t in anchors.values()))
    need(probe[0]["library"]==probe[1]["library"])
    tests={}
    moments=[]
    runs=[]
    u=2*n-1
    for leg in (0,1):
        raw=[anchors[leg][key] for key in "SJT"]
        need(all(r["n"]==n and r["leg"]==leg for r in raw))
        mat=decode(n,leg,probe[leg])
        need(probe[leg]["counts"][:2]==raw[0]["counts"][:2])
        lengths,g,b,k=unpack(raw[0])
        tests["lengths"+str(leg)]=difference(lengths,mat["lengths"],1.e-9,True)
        tests["G"+str(leg)]=difference(g,mat["G"],1.e-9)
        if leg==0:
            x,q=mat["X"],mat["X2"]
        else:
            a,l,m=mat["A"],mat["A2"],mat["AD"]
            psd(np.block([[g,b,a],[b.T,k,m.T],[a.T,m,l]]))
            psd(a+2*u*g)
            need(all(np.max(abs(r[0]))<1.e-9 for r in (a,l,m)))
            x,q=a-b,l+k-m-m.T
        psd(x+u*g)
        psd(q)
        psd(np.block([[g,x],[x.T,q]]))
        need(np.max(abs(x[:,0]+b[:,0]))<1.e-9 and abs(q[0,0]-k[0,0])<1.e-9)
        moments.append(dict(lengths=mat["lengths"],G=mat["G"],X=x,X2=q))
        baseline=study(raw)
        replay=inspect_study(raw,baseline)
        roots=sum(len(stage["roots"]) for case in baseline
                  for series in case["channels"].values() for stage in series)
        need(replay==dict(matrices=9,joint=3,steps=72,roots=roots,estimates=24,ratios=72))
        observations=observe(raw,baseline,x,q)
        result=audit(raw,baseline,x,q,observations)
        need(result==dict(rows=24,pencils=72,contacts=24))
        runs.append(dict(leg=leg,study=hash_json(baseline),studies=baseline,
                         rows=observations,replay=result))
    if n<=6:
        moments.append(decode(n,"explicit",probe["explicit"]))
    for i in range(len(moments)):
        for j in range(i+1,len(moments)):
            for name in ("lengths","G","X","X2"):
                tests[str(i)+str(j)+"_"+name]=difference(moments[i][name],moments[j][name],
                                                          2.e-8 if j==2 else 1.e-9,name=="lengths")
    return dict(n=n,tests=tests,runs=runs,explicit=(n<=6))


def run(label,inputs,out):
    if not __debug__:
        raise RuntimeError("optimized verifier")
    case=json.loads(Path(__file__).with_name("cases.json").read_bytes())
    names=set(case["anchors"])|set(case["inputs"])
    need(set(inputs)==names and len(names)==len(case["anchors"])+len(case["inputs"]))
    need(case["checks"]==CHECKS and not any(out.iterdir()))
    hashes,anchors,probe={},{},{}
    for name,path in inputs.items():
        need([p.name for p in path.iterdir()]==["result.json"])
        raw=(path/"result.json").read_bytes()
        hashes[name]=sha256(raw).hexdigest()
        doc=json.loads(raw)
        need(set(doc)=={"case","label","schema","meta","rows"} and doc["label"]==name)
        if name in case["anchors"]:
            spec=case["anchors"][name]
            need(doc["schema"]=="so3-cap/1" and doc["case"]==spec and spec["kind"]=="stream")
            need([(v["n"],v["sector"]) for v in doc["rows"]]==[
                (n,k) for n in spec["sizes"] for k in spec["sectors"]])
            for v in doc["rows"]:
                need(v["library"]==doc["meta"]["orbit.so"] and v["leg"]==spec["leg"])
                by_key=anchors.setdefault(v["n"],{}).setdefault(v["leg"],{})
                need(v["sector"] not in by_key)
                by_key[v["sector"]]=v
        else:
            spec=case["inputs"][name]
            need(doc["schema"]=="so3-response/1" and doc["case"]==spec)
            need([v["n"] for v in doc["rows"]]==spec["sizes"])
            mode=spec.get("leg","explicit")
            for v in doc["rows"]:
                if mode!="explicit":
                    need(v["library"]==doc["meta"]["response.so"])
                data=probe.setdefault(v["n"],{})
                need(mode not in data)
                data[mode]=v
    need(sorted(probe)==sorted(anchors)==case["sizes"])
    rows=[evaluate(n,probe[n],anchors[n]) for n in case["sizes"]]
    result=dict(schema="so3-response-audit/1",verified=True,inputs=hashes,sizes=case["sizes"],
                checks=CHECKS,calibration=hash_json(rows),assessments=rows)
    with (out/"audit.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(result,allow_nan=False,sort_keys=True)+"\n")
