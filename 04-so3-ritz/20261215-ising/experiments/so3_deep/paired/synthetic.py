"""Nonphysical fixtures only. No solver snapshots, reference or MC files."""
from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path[:0]=[str(HERE),str(ROOT/"so3_deep/paired")]

from joint import analyze
from check_joint import check


def run():
    assert sys.flags.isolated and sys.flags.dont_write_bytecode and __debug__
    calls=0
    accepted=0
    def entry(stream,x):
        return dict(stream=stream,ids=["b%03d"%k for k in range(len(x))],
                    values=np.asarray(x,float))
    def solve(m):
        a,b=m["scalar"]
        return dict(energy=[a,b,m["current"]],ranks=[2,1],flags=[])
    def case(doc,fn=solve):
        nonlocal calls,accepted
        got=analyze(doc,fn)
        got=json.loads(json.dumps(got,allow_nan=False))
        total=sum(len(i) for i in got["deletions"].values())
        assert check(doc,fn,got,atol=1.e-13)==total
        accepted+=int(got["accepted"])
        calls+=1
        return got
    x=np.arange(-8.,9.)
    e0=2+x/40
    es=7+x/10
    ej=6+x/15
    shared=dict(scalar=entry("pair",np.column_stack((e0,es))),current=entry("pair",ej))
    r=case(shared)
    assert r["accepted"] and abs(r["estimate"]["value"]-2.5)<1.e-13
    assert abs(r["full"]["values"][-1]-np.mean(2*(es-e0)/(ej-e0)))>1.e-5
    v=np.array(r["uncertainty"]["covariance"])
    xcov=np.cov(np.vstack((e0,es,ej,es-e0,ej-e0)),ddof=1)/len(e0)
    np.testing.assert_allclose(v[:5,:5],xcov,rtol=1.e-10,atol=1.e-14)
    assert r["uncertainty"]["delta_se"]<r["uncertainty"]["no_covariance_se"]
    ranks=[2,1]
    def mutable(m):
        rank=1+int(m["current"]<5.99)
        out=solve(m)
        ranks[1]=rank
        out["ranks"]=ranks
        m["scalar"][:]=0
        return out
    assert "RANK_CHANGED" in case(shared,mutable)["flags"]
    shuffled=deepcopy(shared)
    for key in ("ids","values"):
        shuffled["current"][key]=shuffled["current"][key][::-1]
    assert case(shuffled)==r
    bad_inputs=0
    for kind in ("missing","duplicate","foreign","nan","inf","complex"):
        bad=deepcopy(shared)
        a=bad["current"]
        if kind=="missing":
            a["ids"]=a["ids"][1:]
            a["values"]=a["values"][1:]
        elif kind=="duplicate":
            a["ids"][1]=a["ids"][0]
        elif kind=="foreign":
            a["ids"][1]="other"
        elif kind=="complex":
            a["values"]=a["values"]+1j
        else:
            a["values"][2]=float(kind)
        try:
            analyze(bad,solve)
        except ValueError:
            bad_inputs+=1
        else:
            raise AssertionError
    anti=dict(shared,current=entry("pair",6-x/15))
    a=case(anti)
    assert a["uncertainty"]["delta_se"]>a["uncertainty"]["no_covariance_se"]
    independent=dict(shared,current=entry("different",ej[:-3]))
    q=case(independent)
    u=np.array(q["uncertainty"]["covariance"])
    assert abs(u[0,2])+abs(u[1,2])<1.e-23
    assert abs(u[0,0]-u[1,0]-u[3,4])<1.e-14 and abs(u[3,4])>1.e-6
    assert abs(q["uncertainty"]["delta_se"]-q["uncertainty"]["separate_sector_se"])<1.e-13
    assert sum(len(rows) for rows in q["deletions"].values())==2*len(x)-3
    sign=dict(shared,current=entry("pair",2.01+x/9))
    z=case(sign)
    assert not z["accepted"] and z["estimate"] is None and z["failures"]
    assert "FIELLER_UNBOUNDED" in z["flags"]
    tiny=dict(shared,current=entry("pair",2.08+x/9))
    z=case(tiny)
    assert "FIELLER_UNBOUNDED" in z["flags"] and not z["accepted"]
    constant=dict(scalar=entry("t",[[2,4]]*8),current=entry("t",[6]*8))
    z=case(constant)
    assert z["flags"]==["NO_RATIO_SCATTER"] and z["estimate"] is None
    forged=deepcopy(z)
    eps=2.**-45
    fake=2*eps**2*7/8
    for i in (0,1):
        forged["deletions"]["t"][i]["values"][5]+=(-1)**i*eps
    forged["accepted"]=True
    forged["flags"]=[]
    forged["uncertainty"]["covariance"][5][5]=fake
    forged["uncertainty"]["streams"]["t"]["cov"][5][5]=fake
    forged["uncertainty"]["se"][5]=fake**.5
    forged["estimate"]=dict(value=1.,se=fake**.5)
    try:
        check(constant,solve,forged,atol=1.e-13)
    except ArithmeticError:
        pass
    else:
        raise AssertionError
    insufficient=case(shared,lambda obs:dict(solve(obs),ranks=[1,1]))
    assert insufficient["flags"]==["RANK_INSUFFICIENT"] and not insufficient["accepted"]
    e=case(dict(constant,current=entry("t",[2]*8)))
    assert e["uncertainty"]["fieller"]["kind"]=="EMPTY" and not e["accepted"]
    def missing(m):
        if m["current"]<5.98:
            return dict(energy=None,ranks=[2,0],flags=[])
        return solve(m)
    def rank(m):
        return dict(solve(m),ranks=[2,1+int(m["current"]<5.99)])
    for fn,f in [(missing,"MISSING"),(rank,"RANK_CHANGED")]:
        xx=case(shared,fn)
        assert f in xx["flags"] and xx["estimate"] is None
    # A nonlinear eigensolve inside every deletion, not an energy per row.
    h=np.zeros((len(x),2,2))
    h[:,0,0]=e0
    h[:,1,1]=es
    h[:,0,1]=h[:,1,0]=.8+x/9
    def diagonalize(m):
        lo,hi=np.linalg.eigvalsh(m["scalar"].astype(np.float64))
        return dict(energy=[lo,hi,m["current"]],ranks=[2,1],flags=[])
    b=case(dict(shared,scalar=entry("pair",h)),diagonalize)
    assert abs(b["full"]["values"][0]-np.linalg.eigvalsh(h.mean(0))[0])<1.e-13
    assert abs(b["full"]["values"][0]-np.linalg.eigvalsh(h)[:,0].mean())>1.e-3
    corruptions=0
    for key in ("delta_se","separate_sector_se","no_covariance_se","covariance","bias","value","se","accepted","deletion","limits"):
        wrong=deepcopy(r)
        if key=="accepted":
            wrong["accepted"]=False
        elif key=="limits":
            wrong["uncertainty"]["fieller"]["limits"][1]+=1
        elif key=="deletion":
            wrong["deletions"]["pair"].pop()
        elif key in ("value","se"):
            wrong["estimate"][key]+=1
        elif key=="covariance":
            wrong["uncertainty"]["covariance"][3][4]=0
        elif key=="bias":
            wrong["uncertainty"]["bias"][5]+=1
        else:
            wrong["uncertainty"][key]+=1
        try:
            check(shared,solve,wrong,atol=1.e-13)
        except ArithmeticError:
            corruptions+=1
        else:
            raise AssertionError
    print("PASS synthetic",calls,"reports",accepted,"accepted",bad_inputs,"invalid inputs",
          corruptions+1,"mutations rejected")


if __name__=="__main__":
    try:
        run()
    except BaseException as e:
        import traceback
        print("BLOCKED",type(e).__name__,[(Path(t.filename).name,t.lineno)
                                      for t in traceback.extract_tb(e.__traceback__)])
        sys.exit(1)
