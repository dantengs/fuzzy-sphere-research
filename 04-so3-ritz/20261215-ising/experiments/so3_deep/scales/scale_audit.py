"""Protected-scale full residuals. No production import or feedback."""
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isfinite, prod, sqrt
from pathlib import Path
import re

import numpy as np
from scipy.linalg import eigh

NAMES = ("G","B","K")
TOL = 5.e-9
CHECKS = ["component","eigenpairs","explicit","full_action","hankel","joint_gram",
          "rank","reference","sensitivity","trace"]


def need(ok):
    if not ok:
        raise ValueError("scale diagnostic")


def near(x,y):
    a,b = np.asarray(x,float),np.asarray(y,float)
    need(a.shape==b.shape and np.all(np.isfinite(a)) and np.all(np.isfinite(b)))
    need(np.all(abs(a-b)<=TOL*np.maximum(1.,abs(b))))


def read(raw):
    def unique(rows):
        out = dict(rows)
        need(len(out)==len(rows))
        return out
    return json.loads(raw,object_pairs_hook=unique,parse_constant=lambda _:need(False))


def exact(d):
    mats = []
    for k in NAMES:
        a = np.asarray(d[k],dtype=object)
        need(a.shape==(2,2) and all(type(x) is float and isfinite(x) for x in a.flat))
        mats.append(np.array([F(v) for v in a.flat],dtype=object).reshape(2,2))
    if "low" in d:
        low = exact(d["low"])
        mats = [x+y for x,y in zip(mats,low)]
    return mats


def reduce_components(n,channel,leg,raw):
    if leg=="explicit":
        need(set(raw)==set(NAMES))
        return exact(raw),None
    ell = 1 if channel=="J" else 2
    start = (0 if leg=="0" else 2 if n==3 and ell==2 else 1)
    nodes = list(range(start,start+ell+1))
    need([item["t"] for item in raw]==nodes)
    xs = [(t+1-n)**2 for t in nodes]
    axis = [(t+1-n)**2 for t in range(2*n-1)]
    need(len(set(xs))==len(nodes))
    weights = [sum(prod(F(u-y,x-y) for y in xs if y!=x) for u in axis) for x in xs]
    for degree in range(ell+1):
        need(sum(w*x**degree for w,x in zip(weights,xs))==sum(x**degree for x in axis))
    combined = [np.full((2,2),F(0),dtype=object) for _ in NAMES]
    amplification = [v.copy() for v in combined]
    for w,z,t in zip(weights,raw,nodes):
        total,sectors,rules,one,bits = z["counts"]
        need(53<=bits<=106 and "low" in z)
        need(total>0 and sectors>0 and rules==8*n*(2*n*n+1)//3)
        need(one==8*min(t+1,2*n-1-t)**2)
        g,b,k = exact(z)
        if t==nodes[0]:
            combined[0] = g
        else:
            near(g,combined[0])
        # Each partial B is Hermitian. The partial K need not be.
        near(b,b.T)
        near(k[0,:],b[1,:])
        for i,m in enumerate((g,b,k)):
            coeff = abs(w)/(2*n-1) if i==0 else abs(w)
            amplification[i] += F(128,2**(bits-1))*coeff*abs(m)
        combined[1] += w*b
        combined[2] += w*k
    return combined,amplification


def verify_grams(n,blocks):
    need(set(blocks)==({"0","1","explicit"} if n<=7 else {"0","1"}))
    output = {}
    for key in ("J","T"):
        # Even when quadrature weights vanish, test every node against the
        # polynomial through the first grid, including reflection at N=3.
        axis = lambda v:(v["t"]+1-n)**2
        primary = blocks["0"][key]
        for y in blocks["1"][key]:
            expected = [np.full((2,2),F(0),dtype=object) for _ in NAMES]
            for x in primary:
                coefficient = prod(F(axis(y)-axis(z),axis(x)-axis(z)) for z in primary if x is not z)
                for i,m in enumerate(exact(x)):
                    expected[i] += coefficient*m
            for got,wanted in zip(exact(y),expected):
                near(got,wanted)
        pairs = {leg:reduce_components(n,key,leg,row[key]) for leg,row in blocks.items()}
        probes = {leg:t[0] for leg,t in pairs.items()}
        errors = [x+y for x,y in zip(pairs["0"][1],pairs["1"][1])]
        for leg,(g,b,k) in probes.items():
            need(g[0,0]>0)
            for idx,m in enumerate((g,b,k)):
                near(m,probes["0"][idx])
                near(m,m.T)
                if n<=7:
                    near(m,probes["explicit"][idx])
            near(g[:,1],b[:,0])
            near(b[:,1],k[:,0])
            for m in (g,k,np.block([[g,b],[b.T,k]])):
                a = np.array(m,float)
                need(np.linalg.eigvalsh((a+a.T)/2)[0]>=-TOL*max(1.,np.max(abs(a))))
            if key=="J":
                near(g[0,0],F(6,(n+2)*(n+3))*F(4*n,5*(n+1))*F(n*(n*n-1),12))
        output[key] = (probes,errors)
    return output


def source_terms(n,key,pole,anchor):
    u = 2*n-1
    if key=="J":
        v,w,t,t2,r = map(F,anchor["moments"]["J"])
        need(t==t2)
        moments = (v,w*u,t*u**2,r*u**3)
        names = anchor["roots"]["J2"]
        initial = anchor["roots"]["J1"]
        keep = anchor["ranks"]["J2"]
        need(len(names)==(2 if keep==2 else 0))
    else:
        a = pole["matrix"]
        i,j = a["columns"].index("T"),a["columns"].index("DT")
        v,w,t = (F(a["G"][a0][a1]) for a0,a1 in ((i,i),(i,j),(j,j)))
        r = F(a["H"][j][j])-u*t
        moments = (v,w,t,r)
        initial = pole["levels"]["stress1"]["roots"]
        names = pole["levels"]["stress2"]["roots"]
        keep = len(names)
    v,w,t,r = moments
    g = np.array([[v,w],[w,t]],dtype=object)
    b = np.array([[w,t],[t,r]],dtype=object)
    need(v>0 and v*t>=w*w and len(initial)==1)
    near(float(initial[0]),u+w/v)
    algebraic = 1+int(v*t>w*w)
    if key=="J":
        ratio = F(10**9-1,10**9+1)**2
        retained = 0 if not t else (1 if w*w>=v*t*ratio else 2)
    else:
        retained = algebraic
    need(keep==retained)
    rank = max(1,keep)
    reason = ("ZERO_IMAGE" if not t else "DEPENDENT" if algebraic==1 else
              "CUTOFF" if retained==1 else "FULL")
    if rank==2:
        eig = u+eigh(np.asarray(b,float),np.asarray(g,float),eigvals_only=True)
        near(names,eig)
    else:
        if algebraic==1:
            need(v*r==w*t)
        if names:
            near(names,initial)
        names = initial
    return g,b,names,rank,retained,reason


def verify_root(g,b,probes,errors,n,rank,energy,ref):
    # Coefficients from the exact first row of (B-e G)c=0. Keep
    # the norm in the denominator instead of rounding the square root.
    e = F(energy)-(2*n-1)
    c = np.array([b[0,1]-e*g[0,1],e*g[0,0]-b[0,0]] if rank==2 else
                 [F(1),F(0)],dtype=object)
    z = c@(g@c)
    need(z>0 and max(abs(((b-e*g)@c)[:rank]))<F(1,10**36)*max(1,max(abs(c))))
    shift = abs(c@(b@c)/z-e)
    need(shift<F(1,10**36))
    x = abs(c)
    def signed(m):
        return c@(m@c)/z
    def absolute(m):
        return x@(abs(m)@x)/z
    values,masses = {},{}
    for leg,(ga,ba,ka) in probes.items():
        near(signed(ga),1)
        near(signed(ba),e)
        values[leg] = signed(ka-2*e*ba+e*e*ga)
        masses[leg] = absolute(ka)+2*abs(e)*absolute(ba)+e*e*absolute(ga)
    base = values["0"]
    need(abs(base-values["1"])<=F(5,10**9)*max(1,abs(base)))
    if n<=7:
        target = values["explicit"]
        for leg in ("0","1"):
            need(abs(values[leg]-target)<=F(1,10**7)*max(1,abs(target)))
    scale = max(F(1),*masses.values())
    budget = (F(128,2**52)+2*shift+F(1,10**36))*scale
    for i,mult in enumerate((e*e,2*abs(e),1)):
        budget += mult*absolute(probes["0"][i]-probes["1"][i])
        budget += mult*absolute(errors[i])
        for leg in ("0","1"):
            if i<2:
                budget += mult*absolute(probes[leg][i]-(g if i==0 else b))
            if n<=7:
                budget += mult*absolute(probes[leg][i]-probes["explicit"][i])
    need(budget<=F(5,10**9)*scale and all(y>=-budget and abs(y-base)<=budget for y in values.values()))
    width = sqrt(float(base)) if base>budget else None
    gap = float(F(energy)-F(ref)) if rank==2 else None
    return dict(E=energy,gap=gap,r2=float(base),r2_alternate=float(values["1"]),
                r2_explicit=float(values["explicit"]) if n<=7 else None,
                sensitivity=float(budget),absolute_terms=float(scale),
                status="ROUNDOFF" if width is None else "RESOLVED",r=width,
                relative=width/gap if width is not None and gap and gap>0 else None)


def validate(n,matrices,pole,anchor):
    states = {}
    for name,(probes,errors) in matrices.items():
        g,b,energies,rank,retained,reason = source_terms(n,name,pole,anchor)
        for gs,bs,ks in probes.values():
            near(gs,g)
            near(bs,b)
        ref = anchor["roots"]["vac2"][0]
        roots = [verify_root(g,b,probes,errors,n,rank,energy,ref) for energy in energies]
        states[name] = dict(rank=rank,retained=retained,rank_status=reason,vacuum=ref,roots=roots)
    return states


def run(label,inputs,out):
    case = read(Path(__file__).with_name("cases.json").read_bytes())
    need(set(inputs)==set(case["inputs"])|set(case["extra"]) and case["checks"]==CHECKS)
    need(not (set(case["inputs"])&set(case["extra"])))
    ns = case["sizes"]
    hashes,blocks,metas = {},{n:{} for n in ns},{n:{} for n in ns}
    def fetch(k):
        directory = inputs[k]
        need([p.name for p in directory.iterdir()]==["result.json"])
        data = (directory/"result.json").read_bytes()
        hashes[k] = sha256(data).hexdigest()
        obj = read(data)
        need(obj["label"]==k)
        return obj
    for k,old in case["inputs"].items():
        obj = fetch(k)
        need(obj["schema"]=="so3-scales/1" and obj["case"]==old)
        need([v["n"] for v in obj["rows"]]==old["sizes"])
        leg = str(old.get("leg","explicit"))
        meta = obj["meta"]
        tags = ["source"] if leg=="explicit" else ["compiler","library","source","contact"]
        need(all(re.fullmatch("[0-9a-f]{64}",meta[t]) for t in tags))
        for row in obj["rows"]:
            n = row["n"]
            need(leg not in blocks[n] and set(row)=={"n","J","T"})
            blocks[n][leg] = row
            metas[n][leg] = meta
    matrices = {n:verify_grams(n,blocks[n]) for n in ns}
    if not case["extra"]:
        gate = dict(schema="so3-matrices/1",sizes=ns,inputs=hashes,verified=True)
        with (out/"audit.json").open("x",encoding="ascii") as f:
            f.write(json.dumps(gate,sort_keys=True,allow_nan=False)+"\n")
        return
    prior = {"pole":{},"anchor":{}}
    for k,old in case["extra"].items():
        obj = fetch(k)
        kind = old["kind"]
        need(obj["schema"]=="so3-block/2" and obj["case"]==dict(kind=kind,sizes=old["sizes"]))
        group = obj["rows"] if kind=="pole" else obj["document"]["points"]
        for item in group:
            n = item["matrix"]["n"] if kind=="pole" else item["n"]
            if n in ns:
                need(n not in prior[kind])
                prior[kind][n] = item
    need(sorted(prior["pole"])==sorted(prior["anchor"])==ns)
    result = [dict(n=n,matrices=blocks[n],metas=metas[n],
                   states=validate(n,matrices[n],prior["pole"][n],prior["anchor"][n])) for n in ns]
    pin = sha256(json.dumps(result,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")).hexdigest()
    doc = dict(schema="so3-scales-audit/1",inputs=hashes,sizes=ns,checks=CHECKS,
               calibration=pin,verified=True,assessments=result)
    with (out/"audit.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(doc,sort_keys=True,allow_nan=False)+"\n")
