"""Standalone nonphysical unit checks for the post-seal verifier.
Never imported in Slurm or by release code. Read only two Python sources.
N sets array sizes. Inputs are artificial diagonal matrices, not solver data.
"""
import copy
import math
import sys
from decimal import Decimal as D, localcontext
from pathlib import Path

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify_release as test
from replay_spectrum import replay
test.replay=replay


def make(n,d,condition):
    u=2*n-1
    cut=1e-8
    i=d-1
    systems,data,full,prefix,old,fidelity={},{},{},{},{},{}
    for index,key in enumerate("SJT"):
        w=8*((n-1)//2 if key=="S" else 1)
        m=w*d//8
        rank=m-int(condition=="deflate" and m>1)
        count=min(rank,2 if key=="S" else 1)
        a=[2.**(t%3) for t in range(rank)]
        if condition=="deflate" and rank>1:
            a[-1]=2.**-9
        e=[float(t+index) for t in range(rank)]
        if key=="S" and condition=="vacuum": e[1]=e[0]
        if key=="S" and condition=="cluster": e[2]=e[1]
        def diagonal(diag):
            out=[D(0)]*(w*w)
            for j,z in enumerate(diag):
                out[j*w+j]=D(z*a[j]**2)
            return out
        r=dict(G=diagonal([1.]*rank),B=diagonal(e),K=diagonal([z*z+.25 for z in e]),
               lengths=[D(1)]*w)
        if key=="S":
            size=rank
            r["X"]=diagonal([3.]*rank)
            q=1. if condition!="zero" else 0.
            for j,t in enumerate((1.,-2.),1):
                if j<rank and condition!="zero":
                    r["X"][j]=r["X"][j*w]=D(t*a[0]*a[j])
                    q+=t*t
            r["Q"]=[sum(r["X"][x*w+k]*r["X"][k*w+y]/D(a[k]**2) for k in range(rank))
                    for x in range(w) for y in range(w)]
            r["Q"][0]=D((9.+q)*a[0]**2)
        data[key]=r
        roots=[]
        old[key]=[u+z for z in e[:count]]
        for j in range(count):
            c=[0.]*m
            c[j]=1./a[j]
            roots.append(dict(energy=u+e[j],shift=[e[j],0.],coefficients=c,low=[0.]*m,
                              width=.5,width_sq=.25,width_sq_tail=0.))
        step=dict(depth=d,cut=cut,rank=rank,roots=roots,flags=["MISSING"] if key=="S" and rank==1 else [],
                  metric=[0.]*(m-rank)+sorted(x*x for x in a))
        systems[key]=[step]*8
        full[key]=[u+z-.25/(6*u-z) for z in e]
        prefix[key]=full[key][:count]
        fidelity[key]=[1.]*count
    b=math.sqrt(q)
    tags=[] if q else ["NO_NORM"]
    weight,total,m,f=None,None,None,None
    mult=0
    if size==1:
        tags.append("NO_S")
    else:
        m=float(bool(q))
        if not m: tags.append("NO_TRANSITION")
        if condition=="vacuum":
            tags+=["NONPOSITIVE","VACUUM_CLUSTER"]
        else:
            mult=2 if condition=="cluster" else 1
            if mult>1: tags.append("S_CLUSTER")
            if q: weight,total=1/q,(5. if mult==2 else 1.)/q
            f=n*n*m/((2*math.pi*(n-1))**2*u)
    contact=dict(mean=3.,connected_sq=q,connected=b,m=m,weight=weight,multiplicity=mult,
                 cluster_weight=total,point=f,r0_over_connected=.5/b if b else None,flags=tags)
    flags=["S_MISSING","S_GAP"] if size==1 else ["S_GAP"] if condition=="vacuum" else []
    info=dict(n=n,cut=cut,depth=d)
    original=dict(**test.gaps(old),**info,flags=flags)
    row=dict(**info,all_energies=full,energies=prefix,original=original,contact=contact,
             fidelity=fidelity,filtered=test.gaps(prefix))
    trial=dict(cut=cut,channels=systems,estimates=[original]*8)
    return row,n,i,trial,systems,data


def main():
    with localcontext() as ctx:
        ctx.prec=192
        cases=[(3,1,"missing"),(5,1,"simple"),(5,1,"zero"),(7,1,"vacuum"),
               (12,8,"deflate"),(7,1,"cluster")]
        for example in cases:
            args=make(*example)
            test.check(*args)
        bad=[("all_energies","S"),("contact","multiplicity"),("contact","cluster_weight"),
             ("energies","J"),("fidelity","T")]
        for field,key in bad:
            row=copy.deepcopy(args[0])
            if field=="contact":
                row[field][key]=1 if key=="multiplicity" else .125
            elif field=="all_energies":
                # Keep the full list sorted and the prefix untouched.
                row[field][key][-1]+=.0001
            else:
                row[field][key][0]-=.25
            try:
                test.check(row,*args[1:])
            except (AssertionError,ArithmeticError):
                continue
            raise AssertionError("mutation accepted")
        print("PASS synthetic cases",len(cases),"rejected",len(bad))


if __name__=="__main__":
    main()
