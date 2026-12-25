"""The encrypted numeric comparison job is the first place where all legs meet."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import numpy as np

from reconstruct import inspect_study, inspect_sensitivity
from spectrum import study, unpack


KEYS = ("S","J","T")
CHECKS = "analytic counts deflation energy explicit frames legs metric nesting norm ratio residual signed stencil".split()


def need(x):
    if not x:
        raise ArithmeticError("restricted comparison")


def dimension(n,k):
    # Count by the sums of the hole and particle orbital indices, not
    # by enumerating any of the states used by the streamed implementation.
    counts = [Counter(map(sum,combinations(range(n),p))) for p in range(3)]
    def ways(a,b):
        s = Counter()
        for i,left in counts[a].items():
            for j,right in counts[b].items():
                s[i+j] += left*right
        return sum(t*t for t in s.values())
    return 2*(ways(0,1)+ways(1,2)) if k=="J" else sum(ways(i,i) for i in range(3))


def validate_row(a,n,k,mode,lib):
    names = {"n","sector","lengths","G","B","K"}
    need(a["n"]==n and a["sector"]==k)
    if mode=="explicit":
        need(set(a)==names and n<=6)
    else:
        need(set(a)==names|{"leg","counts","library","tail"} and a["leg"]==mode)
        need(a["library"]==lib and set(a["tail"])==names-{"n","sector"})
        counts=a["counts"]
        need(len(counts)==6 and all(type(v) is int and v>0 for v in counts))
        need(counts[0]==dimension(n,k) and counts[3]==np.finfo(np.longdouble).nmant+1>=64 and counts[4]>=counts[0])
    lengths,g,b,s=unpack(a)
    d=1 if k!="S" else max(1,(n-1)//2)
    need(len(lengths)==d*8)
    need(min(lengths[:d])>1.e-9)
    for j in range(d):
        stopped=False
        for i in range(j,len(lengths),d):
            need(lengths[i]>=0 and (not stopped or lengths[i]==0))
            if lengths[i]<=1.e-9:
                stopped=True
                need(all(not np.any(t[i]) and not np.any(t[:,i]) for t in (g,b,s)))
    # First step has no clipping. The scalar F anchor has unit pole norm,
    # D F = -X_0 F. The current includes both charge signs.
    u=2*n-1
    if k=="S":
        need(abs(lengths[0]-1)<1.e-13 and abs(lengths[d]**2-u)<1.e-10)
        need(abs(g[0,0]-6/((n+2)*(n+3)))<1.e-11)
        need(abs(b[0,0]/g[0,0]+2*u/(n+1))<1.e-9)
    if k=="J":
        need(abs(lengths[0]**2-n*(n*n-1)/6)<1.e-10)
    for x in (g,b,s):
        need(np.max(abs(x-x.T))<=1.e-9*max(1.,np.max(abs(x))))
    joint=np.block([[g,b],[b.T,s]]).astype(float)
    need(np.linalg.eigvalsh((joint+joint.T)*.5)[0]>=-1.e-9*max(1.,np.max(abs(joint))))


def compare(a,b,bound):
    out = {}
    for name,x,y in zip(("lengths","G","B","K"),unpack(a),unpack(b)):
        if name=="lengths":
            need(np.array_equal(x>1.e-9,y>1.e-9))
        diff=np.abs(x-y)
        worst=float(np.max(diff/np.maximum(1.,np.maximum(abs(x),abs(y)))))
        need(worst<bound)
        out[name]=dict(absolute=float(np.max(diff)),scaled=worst,count=int(x.size))
    return out


def assess(n,by_sector):
    need(set(by_sector)==set(KEYS))
    explicit=n<=6
    comparisons={}
    for k in KEYS:
        legs=by_sector[k]
        need(set(legs)==({0,1,"explicit"} if explicit else {0,1}))
        need(legs[0]["counts"][:2]==legs[1]["counts"][:2])
        need(legs[0]["library"]==legs[1]["library"])
        comparisons[k]=dict(stencil=compare(legs[0],legs[1],1.e-9))
        if explicit:
            comparisons[k]["complete"]=compare(legs[0],legs["explicit"],2.e-8)
            comparisons[k]["other_complete"]=compare(legs[1],legs["explicit"],2.e-8)
    runs=[]
    for leg in (0,1):
        raw=[by_sector[k][leg] for k in KEYS]
        solved=study(raw)
        review=inspect_study(raw,solved)
        verified_roots=sum(len(z["roots"]) for row in solved
                           for channel in row["channels"].values() for z in channel)
        need(review==dict(matrices=9,joint=3,steps=72,roots=verified_roots,estimates=24,ratios=72))
        runs.append(dict(leg=leg,studies=solved,replay=review))
    # Where ill conditioning or a truncated rank changes a result, retain
    # both estimates and label the sensitivity. Never substitute a leg.
    sensitivity=[]
    for d in range(8):
        first=runs[0]["studies"][0]
        flags=[]
        for i,run in enumerate(runs):
            for j,trial in enumerate(run["studies"]):
                if not (i or j):
                    continue
                prefix="leg"+str(i)+"_cut"+str(j)+"_"
                for key in KEYS:
                    x=first["channels"][key][d]
                    y=trial["channels"][key][d]
                    if x["rank"]!=y["rank"]:
                        flags.append(prefix+key+"_RANK")
                    for z,(a,b) in enumerate(zip(x["roots"],y["roots"])):
                        for field in ("energy","width_sq"):
                            if abs(a[field]-b[field])>=1.e-6*max(1.,abs(a[field]),abs(b[field])):
                                flags.append(prefix+key+str(z)+"_"+field)
                for key in ("DeltaS_J","DeltaS_T","ratio"):
                    a,b=(t["estimates"][d][key] for t in (first,trial))
                    if ((a is None)!=(b is None) or
                        (a is not None and abs(a-b)>=1.e-6*max(1.,abs(a),abs(b)))):
                        flags.append(prefix+key)
        sensitivity.append(flags)
    inspect_sensitivity(runs,sensitivity)
    return dict(n=n,explicit=explicit,comparisons=comparisons,runs=runs,sensitivity=sensitivity)


def run(label,inputs,out):
    case=json.loads(Path(__file__).with_name("cases.json").read_bytes())
    need(set(inputs)==set(case["inputs"]) and case["checks"]==CHECKS)
    data,hashes={},{}
    for name,p in inputs.items():
        need([x.name for x in p.iterdir()]==["result.json"])
        b=(p/"result.json").read_bytes()
        hashes[name]=sha256(b).hexdigest()
        doc=json.loads(b)
        spec=case["inputs"][name]
        need(set(doc)=={"case","label","schema","meta","rows"})
        need(doc["case"]==spec and doc["label"]==name and doc["schema"]=="so3-cap/1")
        mode=spec.get("leg","explicit")
        expected=[(n,k) for n in spec["sizes"] for k in spec["sectors"]]
        need([(r["n"],r["sector"]) for r in doc["rows"]]==expected)
        for row,(n,k) in zip(doc["rows"],expected):
            validate_row(row,n,k,mode,doc["meta"].get("orbit.so"))
            group=data.setdefault(n,{}).setdefault(k,{})
            need(mode not in group)
            group[mode]=row
    need(sorted(data)==case["sizes"])
    rows=[assess(n,data[n]) for n in case["sizes"]]
    h=sha256(json.dumps(rows,sort_keys=True,allow_nan=False,separators=(",",":")).encode()).hexdigest()
    result=dict(schema="so3-cap-audit/1",verified=True,inputs=hashes,sizes=case["sizes"],
                checks=CHECKS,calibration=h,assessments=rows)
    with (out/"audit.json").open("x",encoding="ascii") as stream:
        stream.write(json.dumps(result,sort_keys=True,allow_nan=False)+"\n")
