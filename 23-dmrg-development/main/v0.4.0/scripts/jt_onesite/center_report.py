"""Attribute logged Davidson seconds to iterations and mean cost at matched site updates."""
import argparse
import csv
import io
from math import isclose,isfinite
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import combined_report as paired
from trial import allocation,files_of,hashdata,need,order,site_updates

OUT=paired.OUT.parent/"center_profile"


def split(na,ta,nb,tb):
    """Symmetric two-factor identity. Printed times include local setup."""
    need(min(na,nb)>0 and all(isfinite(t) and t>=0 for t in (ta,tb)),"invalid Davidson counter")
    a,b=ta/na,tb/nb
    count=(na-nb)*(a+b)/2
    cost=(na+nb)*(a-b)/2
    need(isclose(count+cost,ta-tb,abs_tol=1e-10),"failed reconstruction")
    return dict(a_n=na,b_n=nb,a_s=ta,b_s=tb,saved_s=ta-tb,count_s=count,cost_s=cost)


def slots(log,n):
    """Index by physical site and direction, even for a right-to-left first sweep."""
    updates=site_updates(log)
    width=2*n-1
    need(len(updates)==2*width,"missing local update")
    seq=list(range(width))
    reverse=int(updates[0][0])!=0
    if reverse:
        seq.reverse()
    need([int(x[0]) for x in updates]==seq+seq[::-1],"unexpected sweep order")
    result={}
    for i,(left,right,m,c,t) in enumerate(updates):
        need(right and int(right)==int(left)+1 and int(m)>0,"expected a two-site update")
        way="left" if reverse!=(i>=width) else "right"
        result[way,int(right)]=(int(m),int(c),float(t))
    need(len(result)==len(updates),"duplicate local update")
    return result


def paired_slots(n,job,logs,phase,role):
    a,b=[slots(logs[role+mode,phase],n) for mode in ("22a","22r")]
    need(a.keys()==b.keys(),"unmatched direction")
    for way,k in sorted(a):
        x,y=a[way,k],b[way,k]
        yield dict(N=n,job=job,phase=phase,role=role,direction=way,cut=k,offset=k-n,
                   a_M=x[0],b_M=y[0],**split(x[1],x[2],y[1],y[2]))


def combine(rows,**tags):
    sums={k:sum(r[k] for r in rows) for k in ("a_n","b_n","a_s","b_s","saved_s","count_s","cost_s")}
    need(rows and isclose(sums["saved_s"],sums["count_s"]+sums["cost_s"],abs_tol=1e-9),"total")
    return dict(N=rows[0]["N"],job=rows[0]["job"],**tags,updates=len(rows),**sums,
                a_s_per_it=sums["a_s"]/sums["a_n"],b_s_per_it=sums["b_s"]/sums["b_n"])


def replay():
    # This command revalidates the Slurm records, Git snapshots, sweep order,
    # truncation, actual state labels and measured outcomes before parsing sites.
    base=paired.replay()
    out=dict(updates=[],regions=[],cuts=[])
    for j,ref,name in zip(base["jobs"],base["comparisons"],paired.CASES):
        n,job=j["N"],j["job"]
        raw=(paired.OUT/(name+".tar.gz")).read_bytes()
        need(ref["size_pass"] and j["receipt"]==hashdata(raw),"unmatched controls")
        _,logs=allocation(files_of(raw),job,n,order(n,"combined"))
        rows=[]
        for phase in ("first","strict"):
            for role in ("j","t"):
                part=list(paired_slots(n,job,logs,phase,role))
                for mode,col in (("22a","a"),("22r","b")):
                    source,=[r for r in base["phases"] if r["N"]==n and r["run"]==role+mode and r["phase"]==phase]
                    for radius,key in ((n,""),(2,"center_")):
                        selected=[r for r in part if abs(r["offset"])<=radius]
                        need(sum(v[col+"_n"] for v in selected)==source[key+"Ndav"] and
                             abs(sum(v[col+"_s"] for v in selected)-source[key+"Tdav"])<1e-10,
                             "site sum differs from audited counter")
                rows.extend(part)
        out["updates"].extend(rows)
        for phase in ("first","strict","both"):
            group=[r for r in rows if phase=="both" or r["phase"]==phase]
            for role in ("j","t","both"):
                sub=[r for r in group if role=="both" or r["role"]==role]
                for kind,radius in (("all",n),("center5",2),("center3",1),("middle",0)):
                    data=[r for r in sub if abs(r["offset"])<=radius]
                    out["regions"].append(combine(data,phase=phase,role=role,region=kind))
            for k in range(1,2*n):
                out["cuts"].append(combine([r for r in group if r["cut"]==k],phase=phase,cut=k,offset=k-n))
    return out


def verify(write=False):
    data=replay()
    for name,rows in data.items():
        output=io.StringIO()
        w=csv.DictWriter(output,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        raw=output.getvalue().encode()
        file=OUT/(name+".csv")
        if write and not file.exists():
            OUT.mkdir(parents=True,exist_ok=True)
            with file.open("xb") as stream:
                stream.write(raw)
        need(raw==file.read_bytes(),"different "+name)
        print(name,len(rows),hashdata(raw))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true")
    verify(ap.parse_args().write)
