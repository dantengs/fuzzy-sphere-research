"""Only the post-seal audit reads the fixed 2.0.0 poles and Ritz coefficients."""
import json
from fractions import Fraction as F
from hashlib import sha256
from math import isfinite, sqrt
from pathlib import Path
import re

import numpy as np

TOL = 5.e-9
SPACES = ("one","pair","shared1","shared2","all1","all2")
KEYS = ("G","B","K")
CHECKS = ["closure","coefficients","full_action","hermitian","independent_small",
          "joint_gram","rotations","sensitivity","v2_pencil"]


def need(ok):
    if not ok:
        raise ArithmeticError("independent residual verification")


def parse(raw):
    def unique(pairs):
        d = dict(pairs)
        need(len(pairs)==len(d))
        return d
    return json.loads(raw,object_pairs_hook=unique,parse_constant=lambda _:need(False))


def near(x,y):
    a,b = np.asarray(x,float),np.asarray(y,float)
    need(a.shape==b.shape and np.all(np.isfinite(a)) and np.all(np.isfinite(b)))
    need(np.all(abs(a-b)<=TOL*np.maximum(1.,abs(b))))


def exact(m):
    return np.array([[F(x) for x in row] for row in m],dtype=object)


def size(m):
    return max(1.,float(np.max(abs(m))))


def matrices(row,n,leg):
    width = 2*(1+(n+1)//2)
    explicit = leg=="exact"
    need(row["n"]==n and set(row)==set(KEYS)|{"n"}|(set() if explicit else {"counts"}))
    if not explicit:
        total,sectors,rules,one = row["counts"]
        need(total>=1 and sectors>=1 and rules==8*(2*sum(j*j for j in range(1,n))+n*n))
        need(one==8*(int(leg)+1)**2)
    for key in KEYS:
        m = row[key]
        need(len(m)==width and all(len(r)==width for r in m))
        for r in m:
            for v in r:
                need((type(v) is str and str(F(v))==v) if explicit else (type(v) is float and isfinite(v)))
    g,b,k = [np.asarray(exact(row[key]),float) for key in KEYS]
    d = width//2
    for m in (g,b,k):
        need(np.all(np.isfinite(m)) and np.max(abs(m.T-m))<=TOL*size(m))
        near(m[:,d],-m[:,1])
        for i in (0,d):
            near(m[:,i+1:i+d].sum(axis=1),n*m[:,i])
    near(g[0,0],6/((n+2)*(n+3)))
    near(b[0,0],-2*(2*n-1)*g[0,0]/(n+1))
    near(b[:,:d],g[:,d:])
    near(k[:,:d],b[:,d:])
    for m in (g,k,np.block([[g,b],[b.T,k]])):
        need(np.linalg.eigvalsh((m+m.T)/2)[0]>=-TOL*size(m))
    # Physical linear dependence of the columns persists after D.
    values,vectors = np.linalg.eigh((g+g.T)/2)
    rank = 2 if n==3 else 2*((n+1)//2)-1
    need(np.max(abs(values[:-rank]))<=1.e-11*size(g) and values[-rank]>1.e-11*size(g))
    need(np.max(abs(k@vectors[:,:-rank]))<=TOL*size(k))
    return g,b,k


def v2(item,n):
    pole = item["matrix"]
    names = ["A"]+["X"+str(i) for i in range(0,n,2)]+["T"]
    need(pole["n"]==n and pole["columns"]==names+["D"+s for s in names])
    d = len(names)
    keep = [j for j in range(2*d) if j%d!=d-1]
    g,h = [exact(pole[k])[np.ix_(keep,keep)] for k in ("G","H")]
    need(np.array_equal(g,g.T) and np.array_equal(h,h.T))
    return g,h-(2*n-1)*g,keep


def variance(mats,c,e):
    # Contract the stored rational/decimal/binary inputs exactly, including
    # cancellation in the signed variance. Rounding happens only on output.
    g,b,k = mats
    quad = lambda m: c@(m@c)
    result = quad(k)-2*e*quad(b)+e**2*quad(g)
    ac = abs(c)
    terms = ac@((abs(k)+2*abs(e)*abs(b)+e**2*abs(g))@ac)
    return result,terms,quad(g),quad(b)


def evaluate(item,n,raw):
    g,b,keep = v2(item,n)
    ksets = {leg:tuple(exact(row[key]) for key in KEYS) for leg,row in raw.items()}
    for gg,bb,kk in ksets.values():
        near(gg,g)
        near(bb,b)
        near(bb+(2*n-1)*gg,b+(2*n-1)*g)
    if n<=6:
        eg,eb,ek = ksets["exact"]
        need(np.array_equal(eg,g) and np.array_equal(eb,b))
    a0,a1 = ksets["0"],ksets["1"]
    # Preserve non-symmetric entrywise discrepancies as measured.
    discrepancies = [abs(x-y) for x,y in zip(a0,a1)]
    for j,truth in enumerate((g,b)):
        discrepancies[j] = discrepancies[j]+abs(a0[j]-truth)+abs(a1[j]-truth)
    if "exact" in ksets:
        discrepancies[2] += abs(a0[2]-ek)+abs(a1[2]-ek)
    states = {}
    for space in SPACES:
        data = item["levels"][space]
        energies = list(map(F,data["roots"]))
        coeff = data["coefficients"]
        need(energies==sorted(energies) and len(energies)==len(coeff)==data["rank"]>=1)
        delta = energies[1]-energies[0] if len(energies)>1 else None
        rows = []
        previous = []
        for i,(u,column) in enumerate(zip(energies,coeff)):
            need(len(column)==len(keep)+2 and all(F(v)==0 for j,v in enumerate(column) if j not in keep))
            c = np.asarray([F(column[j]) for j in keep],dtype=object)
            e = u-(2*n-1)
            normal = abs(c@(g@c)-1)
            diff = abs(c@(b@c)-e)
            need(max(normal,diff)<F(1,10**48))
            for old in previous:
                need(abs(old@(g@c))<F(1,10**48))
            previous.append(c)
            values = {}
            for leg,mat in ksets.items():
                v,terms,gg,bb = variance(mat,c,e)
                near(gg,1)
                near(bb,e)
                values[leg] = (v,terms)
            sq,mag = values["0"]
            _,other = values["1"]
            need(abs(sq-values["1"][0])<=F(5,10**9)*max(1,abs(sq)))
            if n<=6:
                oracle = values["exact"][0]
                for leg in ("0","1"):
                    need(abs(values[leg][0]-oracle)<=F(1,10**7)*max(1,abs(oracle)))
            err = variance(discrepancies,abs(c),-abs(e))[0]
            # A numerical sensitivity estimate, not a statistical or rigorous
            # upper bound on all systematic errors common to both methods.
            scale = max(F(1),mag,other)
            budget = (err+F(128,2**52)*scale+(normal+2*diff+F(1,10**48))*scale)
            need(all(abs(v-sq)<=budget and v>=-budget for v,_ in values.values()))
            need(budget<=F(5,10**9)*scale)
            resolved = sq>budget
            r = sqrt(float(sq)) if resolved else None
            rows.append(dict(index=i,E=data["roots"][i],r2=float(sq),
                             r2_alternate=float(values["1"][0]),
                             r2_explicit=float(values["exact"][0]) if n<=6 else None,
                             sensitivity=float(budget),absolute_terms=float(mag),
                             status="RESOLVED" if resolved else "ROUNDOFF",r=r,
                             relative=r/float(delta) if resolved and delta and delta>0 else None))
        states[space] = dict(roots=rows,gap=float(delta) if delta is not None else None)
    return states


def run(label,inputs,out):
    case = parse(Path(__file__).with_name("cases.json").read_bytes())
    need(set(inputs)==set(case["inputs"])|set(case["extra"]) and case["checks"]==CHECKS)
    need(not (set(case["inputs"])&set(case["extra"])))
    ns = case["sizes"]
    hashes,blocks,metas,poles = {},{n:{} for n in ns},{n:{} for n in ns},{}
    def fetch(k):
        directory = inputs[k]
        need([p.name for p in directory.iterdir()]==["result.json"])
        data = (directory/"result.json").read_bytes()
        hashes[k] = sha256(data).hexdigest()
        obj = parse(data)
        need(obj["label"]==k)
        return obj
    for k,old in case["inputs"].items():
        obj = fetch(k)
        need(obj["schema"]=="so3-norm/1" and obj["case"]==old)
        need([v["n"] for v in obj["rows"]]==old["sizes"])
        leg = str(old.get("leg","exact"))
        meta = obj["meta"]
        tags = ["source"] if leg=="exact" else ["compiler","library","source"]
        need(all(re.fullmatch("[0-9a-f]{64}",meta[t]) for t in tags))
        for row in obj["rows"]:
            n = row["n"]
            need(leg not in blocks[n])
            blocks[n][leg] = row
            metas[n][leg] = meta
    for n in ns:
        need(set(blocks[n])==({"0","1","exact"} if n<=6 else {"0","1"}))
        computed = {a:matrices(m,n,a) for a,m in blocks[n].items()}
        for a,t in computed.items():
            for x,y in zip(t,computed["0"]):
                near(x,y)
    if not case["extra"]:
        # A separate Slurm job validates these matrices before any old
        # pole file can enter the subsequent residual verifier's snapshot.
        gate = dict(schema="so3-matrices/1",sizes=ns,inputs=hashes,verified=True)
        with (out/"audit.json").open("x",encoding="ascii") as f:
            f.write(json.dumps(gate,sort_keys=True,allow_nan=False)+"\n")
        return
    # Only after independent matrices are complete and checked do we
    # consume the already published, separately authenticated Ritz data.
    for k,old in case["extra"].items():
        obj = fetch(k)
        need(obj["schema"]=="so3-block/2" and obj["case"]==dict(kind="pole",sizes=old["sizes"]))
        need([r["matrix"]["n"] for r in obj["rows"]]==old["sizes"])
        for item in obj["rows"]:
            n = item["matrix"]["n"]
            if n in ns:
                need(n not in poles)
                poles[n] = item
    need(sorted(poles)==ns)
    result = [dict(n=n,matrices=blocks[n],metas=metas[n],
                   states=evaluate(poles[n],n,blocks[n])) for n in ns]
    pin = sha256(json.dumps(result,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")).hexdigest()
    doc = dict(schema="so3-norm-audit/1",inputs=hashes,sizes=ns,checks=CHECKS,
               calibration=pin,verified=True,assessments=result)
    with (out/"audit.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(doc,sort_keys=True,allow_nan=False)+"\n")
