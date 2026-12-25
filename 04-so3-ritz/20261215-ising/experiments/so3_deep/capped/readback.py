"""Read the S dimension from trial ZIPs or Capped-results.zip, using only Python 3.9+.

The checker validates all reported roots by contracting G, B and K with the
saved coefficients in 80-digit decimal arithmetic. It then verifies every
dimension, width and rank column, including missing entries. It does not
re-solve the eigenproblem or prove eigenstate identification. An optional
external SHA-256 pins the input. Without it only consistency is tested.
"""
import argparse
import csv
from decimal import Decimal as D, localcontext
from hashlib import sha256
from io import BytesIO, StringIO
import json
import math
from pathlib import Path
import sys
import zipfile

CUTS = (1.e-8,1.e-7,1.e-9)
KEYS = ("S","J","T")
HEAD = ("N depth cut vacuum s j t DeltaS_J DeltaS_T ratio rank_S rank_J rank_T "
        "r2_0 r2_S r2_J r2_T r0_over_s rS_over_s rJ_over_j rT_over_t flags").split()


def require(ok):
    if not ok:
        raise ArithmeticError("inconsistent record")


def digest(buf):
    return sha256(buf).hexdigest()


def decode(buf):
    def unique(pairs):
        require(len(dict(pairs))==len(pairs))
        return dict(pairs)
    return json.loads(buf,object_pairs_hook=unique)


def load(data):
    with zipfile.ZipFile(BytesIO(data)) as z:
        names=z.namelist()
        require(len(set(names))==len(names) and sum(i.file_size for i in z.infolist())<256*1024**2)
        if names==["dimensions.csv","results.json"]:
            doc=decode(z.read("results.json"))
            require(doc["version"]=="2.1.0")
            return [(z.read("dimensions.csv"),doc["records"])]
        meta=decode(z.read("sources.json"))
        require(meta["schema"]=="so3-publication/2" and sorted([*meta["files"],"sources.json"])==names)
        for name,h in meta["files"].items():
            require(digest(z.read(name))==h)
        rows=[[],[]]
        for group in meta["groups"]:
            audit=decode(z.read("raw/"+group["raw"]+".json"))
            require(audit["schema"]=="so3-cap-audit/1" and audit["verified"] is True)
            require(group["sizes"]==audit["sizes"]==[r["n"] for r in audit["assessments"]])
            sources={}
            for name,h in audit["inputs"].items():
                raw=z.read("raw/"+name+".json")
                require(digest(raw)==h)
                doc=decode(raw)
                require(doc["label"]==name and doc["schema"]=="so3-cap/1")
                if doc["case"]["kind"]=="stream":
                    for v in doc["rows"]:
                        key=(v["n"],v["sector"],v["leg"])
                        require(key not in sources)
                        sources[key]=v
            for entry in audit["assessments"]:
                n=entry["n"]
                require([x["leg"] for x in entry["runs"]]==[0,1])
                for i,run in enumerate(entry["runs"]):
                    raw=[sources[n,k,i] for k in KEYS]
                    rows[i].append(dict(n=n,raw=raw,studies=run["studies"]))
        require(all([x["n"] for x in group]==list(range(3,13)) for group in rows))
        return [(z.read(name),r) for r,name in zip(rows,("dimensions.csv","alternate.csv"))]


def combine(high,low):
    require(type(high) is type(low) is float and math.isfinite(high) and math.isfinite(low))
    require(math.fsum([high,low])==high)
    return D(high)+D(low)


def close(x,y):
    require(abs(x-y)<=D("1e-6")*max(1,abs(y)))


def validate_roots(step,moments,n,key,d,cut):
    b=d*((n-1)//2 if key=="S" else 1)
    values=step["metric"]
    require(step["cut"]==cut and step["depth"]==d and len(values)==b and
            sorted(values)==values and values[-1]>0)
    rank=sum(a>cut*max(values) for a in values)
    require(rank>0 and rank==step["rank"] and len(step["roots"])==min(rank,2 if key=="S" else 1))
    for root in step["roots"]:
        require(len(root["coefficients"])==len(root["low"])==b)
        c=list(map(combine,root["coefficients"],root["low"]))
        def quad(a):
            return sum(c[i]*sum(a[i][j]*c[j] for j in range(b)) for i in range(b))
        g,h,k=map(quad,moments)
        close(g,1)
        e=combine(*root["shift"])
        close(h/g,e)
        require(abs((e+2*n-1)-D(root["energy"]))<=D("1e-14")*max(1,abs(e+2*n-1)))
        v=combine(root["width_sq"],root["width_sq_tail"])
        close(k-2*e*h+g*e*e,v)
        require(root["width"]==(None if v<0 else math.sqrt(root["width_sq"])))
    return step["roots"]


def inspect(data,leg,records):
    table=csv.DictReader(StringIO(data.decode("utf-8-sig")),strict=True)
    require(table.fieldnames==HEAD)
    require(records and len({r["n"] for r in records})==len(records))
    summary=[]
    for item in records:
        n=item["n"]
        require(type(n) is int and 3<=n<=16 and [r["sector"] for r in item["raw"]]==list(KEYS))
        matrices={}
        for doc in item["raw"]:
            k=doc["sector"]
            require(doc["n"]==n and doc["leg"]==leg)
            matrices[k]=[]
            m=8*((n-1)//2 if k=="S" else 1)
            for name in "GBK":
                hi,lo=doc[name],doc["tail"][name]
                require(len(hi)==len(lo)==m and all(len(a)==m for a in hi+lo))
                matrices[k].append([list(map(combine,x,y)) for x,y in zip(hi,lo)])
        require([r["cut"] for r in item["studies"]]==list(CUTS))
        for series in item["studies"]:
            cut,group=series["cut"],series["channels"]
            require(all(len(group[k])==8 for k in KEYS) and len(series["estimates"])==8)
            for d,result in enumerate(series["estimates"],1):
                modes=[]
                for k in KEYS:
                    modes.extend(validate_roots(group[k][d-1],matrices[k],n,k,d,cut))
                    if k=="S" and len(modes)==1:
                        modes.append({})
                vacuum=modes[0]["energy"]
                s,j,t=[r["energy"]-vacuum if r else None for r in modes[1:]]
                valid=s is not None and s>0
                flags=[k+"_"+flag for k in KEYS for flag in group[k][d-1]["flags"]]
                flags.extend(flag for bad,flag in [(not valid,"S_GAP"),(j<=0,"J_SCALE"),(t<=0,"T_SCALE")] if bad)
                actual=dict(n=n,depth=d,cut=cut,vacuum=vacuum,s=s,j=j,t=t,flags=flags,
                            DeltaS_J=2*s/j if valid and j>0 else None,
                            DeltaS_T=3*s/t if valid and t>0 else None,
                            ratio=2*t/(3*j) if j>0 and t>0 else None)
                require(actual==result)
                width=[r["width"]/g if g is not None and g>0 and r.get("width") is not None else None
                       for r,g in zip(modes,(s,s,j,t))]
                values=[n,d,cut,vacuum,s,j,t,actual["DeltaS_J"],actual["DeltaS_T"],actual["ratio"],
                        *[group[k][d-1]["rank"] for k in KEYS],*[r.get("width_sq") for r in modes],
                        *width,"|".join(flags)]
                row=next(table)
                require(row==dict(zip(HEAD,["" if x is None else str(x) for x in values])))
                if cut==CUTS[0] and d==8:
                    summary.append(row)
    require(next(table,None) is None)
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path,help="Capped-results.zip or a standalone output ZIP")
    parser.add_argument("--sha256",help="expected SHA-256 of the archive from a trusted receipt")
    parser.add_argument("--show",action="store_true",help="print the first summation at depth 8 and 1e-8 cutoff")
    args=parser.parse_args()
    data=args.archive.read_bytes()
    checksum=digest(data)
    if args.sha256:
        require(checksum==args.sha256.lower())
    with localcontext() as ctx:
        ctx.prec=80
        checks=[inspect(content,i,items) for i,(content,items) in enumerate(load(data))]
    print("PASS",len(checks[0]),"shells",sum(map(len,checks))*24,"rows",checksum)
    if args.show:
        print("N  DeltaS_J  DeltaS_T  ratio  first-leg flags")
        for row in checks[0]:
            print(*(row[key] or "-" for key in ("N","DeltaS_J","DeltaS_T","ratio","flags")))


if __name__=="__main__":
    try:
        main()
    except Exception as e:
        print("BLOCKED",type(e).__name__,file=sys.stderr)
        sys.exit(1)
