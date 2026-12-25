"""Authenticated comparison worker. Never used in generating trial columns."""
from collections import Counter
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import json

import numpy as np

from cap_audit import assess as replay_parent, validate_row
from contact import confirm
from evaluate import (LD, FIELDS, PRIMARY, CUTS, SECTORS, check, width, largest,
                      field, decode, compare, psd, difference, nested, direct)
from spectrum import unpack, levels
from check_rows import verify


CHECKS="anchor caps closure coefficients contact explicit frames leg low nesting parent rank replay sign support trace".split()


def boundary_count(n,key):
    def one(size):
        return Counter(map(sum,combinations(range(n),size)))
    a=one(3)
    b=one(2) if key=="J" else a
    total=Counter()
    for i,x in a.items():
        for j,y in b.items():
            total[i+j]+=x*y
    return sum(v*v for v in total.values())*(2 if key=="J" else 1)


def raw_moments(scan,n,key,cap):
    m=width(n,key)
    b=8*m
    check(set(scan)==set(FIELDS)|{"cap","tail"} and scan["cap"]==cap)
    check(set(scan["tail"])==set(FIELDS))
    r,g,h,k=[field(scan[t],scan["tail"][t],(b,) if t=="lengths" else (b,b)) for t in FIELDS]
    check(np.min(r[:m])>1.e-9 and g[0,0]>1.e-15)
    for branch in range(m):
        stopped=False
        for i in range(branch,b,m):
            check(r[i]>=0 and (not stopped or r[i]==0))
            if r[i]<=1.e-9:
                stopped=True
                check(all(not np.any(z[i]) and not np.any(z[:,i]) for z in (g,h,k)))
    for a in (g,k,h+(2*n-1)*g,np.block([[g,h],[h.T,k]])):
        psd(a)
    return r,g,h,k


def full_scan(n,key,row):
    c=3 if key=="J" else 4
    check(set(row)=={"n","sector","scan","aug"} and len(row["scan"])==3 and n<=8)
    cuts=(c,c+2,2*n-(key=="J"))
    scanned=[raw_moments(rec,n,key,cut) for rec,cut in zip(row["scan"],cuts)]
    first=scanned[0]
    for i,q in enumerate(scanned[1:],1):
        for x,y in zip(first,q):
            compare(x.flat[0],y.flat[0],2.e-9)
        if cuts[i]==cuts[i-1]:
            for x,y in zip(scanned[i-1],q):
                compare(x,y,1.e-12)
    b=len(first[0])
    check(set(row["aug"])=={"G","B","tail"} and set(row["aug"]["tail"])=={"G","B"})
    g,h=[field(row["aug"][t],row["aug"]["tail"][t],(3*b,3*b)) for t in ("G","B")]
    for a,t in zip((g,h),first[1:3]):
        compare(a[:b,:b],t,1.e-15)
    psd(g)
    psd(h+(2*n-1)*g)
    compare(g[:,b:2*b]+g[:,2*b:],h[:,:b],1.e-8)
    compare(h[:b,b:2*b]+h[:b,2*b:],first[3],1.e-8)
    return scanned,(g,h)


def coefficients(n,key,trial,old):
    k=2 if key=="S" else 1
    parent=trial["parent"]
    b=len(old[0])
    roots=levels(parent,PRIMARY)[-1]
    active=trial["active"]
    check(type(active) is int and 1<=active==len(roots["roots"])<=k)
    c=decode(trial["C"],(b,k))
    # The canonical coefficients may have arbitrary independent signs on
    # different BLAS builds. Check membership in the actual retained span,
    # not just the projected vectors, to exclude a Gram-null addition.
    check(not np.any(c[:,active:]))
    record=dict(rank=roots["rank"],added=[],flags=roots["flags"],
                coeff={t:[v[:active] for v in trial["C"][t]] for t in ("hi","lo")},
                energy=[z["energy"] for z in roots["roots"]],
                variance=[z["width_sq"] for z in roots["roots"]])
    check(verify(*old[1:],n,key,record,"direct",PRIMARY)==active)
    delta=[]
    for i,a in enumerate(roots["roots"]):
        x=np.array(a["coefficients"],LD)+np.array(a["low"],LD)
        if x@c[:,i]<0:
            x=-x
        err=largest(x-c[:,i])/max(1.,largest(x))
        check(err<2.e-5)
        delta.append(err)
    return c,delta


def expand(n,key,trial,leg,control):
    check(set(trial)=={"n","sector","parent","C","insert","counts","active","two"})
    check((trial["two"] is not None)==(key=="S"))
    parent=trial["parent"]
    check((parent["n"],parent["sector"],parent["leg"])==(n,key,leg))
    validate_row(parent,n,key,leg,parent["library"])
    old=unpack(parent)
    r,g,h,k=old
    b=len(r)
    c,errors=coefficients(n,key,trial,old)
    m=c.shape[1]
    count,high,groups,edge,bits=trial["counts"]
    check(all(type(i) is int for i in trial["counts"]))
    check(0<groups<=count==parent["counts"][0]+high and edge>=0)
    check(high==boundary_count(n,key) and bits==parent["counts"][3])
    extra=decode(trial["insert"],(2,b+2*m,2*m))
    # Only cross rows <-old|...-> are stored. Test the new diagonal blocks
    # for Hermiticity before using the transpose to fill the reverse cross.
    result=[]
    for a,y in zip((g,h),extra):
        compare(y[b:],y[b:].T,2.e-8)
        result.append(np.block([[a,y[:b]],[y[:b].T,y[b:]]]))
    G,B=result
    for i in range(trial["active"],m):
        for x in (G,B):
            for pos in (b+i,b+m+i):
                check(not np.any(x[pos]) and not np.any(x[:,pos]))
    psd(G)
    psd(B+(2*n-1)*G)
    z=np.vstack([np.eye(m,dtype=LD)]*2)
    closed=[
        compare(G[:,b:]@z,B[:,:b]@c,1.e-7),
        compare(B[:b,b:]@z,k@c,1.e-7),
        compare(z.T@G[b:,b:]@z,c.T@k@c,1.e-7)]
    evidence=dict(coefficient=errors,closure=closed,counts=trial["counts"])
    if control is not None:
        scan,full=control
        evidence["base"]=[compare(a,x,2.e-8) for a,x in zip(old,scan[0])]
        check(np.array_equal(r>1.e-9,scan[0][0]>1.e-9))
        v=np.zeros((3*b,b+2*m),dtype=LD)
        v[:b,:b]=np.eye(b)
        v[b:2*b,b:b+m]=v[2*b:,b+m:]=c
        evidence["compressed"]=[compare(a,v.T@x@v,2.e-7) for a,x in zip(result,full)]
    return tuple(result),old[1:],c,evidence


def assess(n,data):
    check(set(data)==set(SECTORS))
    small=n<=8
    old={}
    explicit={}
    evidence={}
    blocks=[{},{}]
    uncompressed=[{},{}]
    two=confirm(n,data["S"][0]["two"],data["S"][1]["two"])
    for key in SECTORS:
        group=data[key]
        check(set(group)==({0,1,"explicit"} if small else {0,1}))
        old[key]={j:group[j]["parent"] for j in (0,1)}
        control=None
        if small:
            control=full_scan(n,key,group["explicit"])
            explicit[key]=control[0]
            if n<=6:
                base=group["explicit"]["scan"][0]
                old[key]["explicit"]=dict(n=n,sector=key,**{k:base[k] for k in FIELDS})
                validate_row(old[key]["explicit"],n,key,"explicit",None)
        legs=[]
        coeff=[]
        for leg in (0,1):
            a,r,c,info=expand(n,key,group[leg],leg,control)
            uncompressed[leg][key]=r
            blocks[leg][key]=a
            legs.append(info)
            coeff.append(c)
        check(legs[0]["counts"][:3]==legs[1]["counts"][:3])
        b,m=coeff[0].shape
        shifts=np.ones(b+2*m,dtype=LD)
        same=[]
        for i in range(m):
            u,v=(x[:,i] for x in coeff)
            s=-1 if u@v<0 else 1
            shifts[b+i]=shifts[b+m+i]=s
            same.append(largest(u-s*v)/max(1.,largest(u),largest(v)))
        # Report all sensitivity, even if a different retained basis makes
        # individual columns noncomparable. Never replace one by the other.
        diff=[largest((u-shifts[:,None]*v*shifts[None,:])/np.maximum(1.,np.maximum(abs(u),abs(v))))
              for u,v in zip(blocks[0][key],blocks[1][key])]
        if max(same)<1.e-9:
            check(max(diff)<2.e-6)
        evidence[key]=dict(legs=legs,coefficient=same,element=diff,
                           sensitive=bool(max(same+diff)>=1.e-6))
    # Legacy audit carries independent reconstruction and both stencils,
    # and uses the complete uncompressed first cap at N<=6.
    parent=replay_parent(n,old)
    results=[]
    for leg in (0,1):
        rows=nested(n,blocks[leg],leg)
        for key in SECTORS:
            a=rows[0]["channels"][key]
            b=parent["runs"][leg]["studies"][0]["channels"][key][-1]
            check(a["rank"]==b["rank"])
            compare(a["energy"],[x["energy"] for x in b["roots"]],2.e-6)
        results.extend(rows)
        if n>=8:
            results.extend(direct(n,uncompressed[leg],"common",leg))
    if small:
        for j,kind in enumerate(("base","plus2","full")):
            results.extend(direct(n,{k:explicit[k][j][1:] for k in SECTORS},kind))
    baseline={}
    for rec in results:
        code=(rec.get("mode"),rec.get("kind"),rec.get("depth"))
        if code not in baseline:
            check(rec["cut"]==PRIMARY and rec.get("leg") in (0,None))
            baseline[code]=rec
        rec["sensitivity"]=difference(baseline[code],rec)
    return dict(n=n,contact=two,evidence=evidence,comparison=parent["comparisons"],
                sensitivity=parent["sensitivity"],replay=[r["replay"] for r in parent["runs"]],
                rows=results)

def run(label,inputs,out):
    case=json.loads(Path(__file__).with_name("cases.json").read_bytes())
    sizes=case["sizes"]
    checks=[tag for tag in CHECKS if max(sizes)<=8 or tag not in ("caps","explicit")]
    if min(sizes)>=8:
        checks.append("common")
    elif 8 in sizes:
        checks.append("common8")
    check(set(inputs)==set(case["inputs"]) and case["checks"]==checks)
    data,hashes={},{}
    for name,p in inputs.items():
        check([x.name for x in p.iterdir()]==["result.json"])
        b=(p/"result.json").read_bytes()
        hashes[name]=sha256(b).hexdigest()
        doc=json.loads(b)
        spec=case["inputs"][name]
        check(set(doc)=={"case","label","schema","meta","rows"})
        check(doc["case"]==spec and doc["label"]==name and doc["schema"]=="so3-boundary/1")
        mode=spec.get("leg","explicit")
        expected=[(n,k) for n in spec["sizes"] for k in spec["sectors"]]
        check([(r["n"],r["sector"]) for r in doc["rows"]]==expected)
        for row,(n,k) in zip(doc["rows"],expected):
            if mode!="explicit":
                check(row["parent"]["library"]==doc["meta"]["boundary.so"])
                check(type(mode) is int and mode in (0,1))
            group=data.setdefault(n,{}).setdefault(k,{})
            check(mode not in group)
            group[mode]=row
    check(sorted(data)==case["sizes"])
    rows=[assess(n,data[n]) for n in case["sizes"]]
    h=sha256(json.dumps(rows,sort_keys=True,allow_nan=False,separators=(",",":")).encode()).hexdigest()
    result=dict(schema="so3-boundary-audit/1",verified=True,inputs=hashes,sizes=case["sizes"],
                checks=checks,calibration=h,assessments=rows)
    with (out/"audit.json").open("x",encoding="ascii") as stream:
        stream.write(json.dumps(result,sort_keys=True,allow_nan=False)+"\n")
