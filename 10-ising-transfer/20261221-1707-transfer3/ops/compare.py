"""Only the release stage opens both sealed estimates."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.stats import t as student

def require(ok):
    if not ok:
        raise ValueError("invalid input")

def compare(m, e):
    require(m["samples"]==8192 and m["draws"]>=m["samples"])
    require(m["worst_residual"]<1e-9 and m["worst_condition"]<=1e8)
    require((e["N"],e["Ne"],e["h"],e["V0"],e["V1"])==(3,3,3.16,9.5,2.0))
    require(e["diagnostics"]["dim_scalar"]==2 and len(e["rows"])==3)
    for key in ("angular_residual","eigen_residual","orthogonality","commutator","direct_residual"):
        require(0<=e["diagnostics"][key]<=1e-9)
    exact = [e["E0"],e["E1"],e["gap"]]
    require(exact[1]>exact[0] and abs(exact[2]-exact[1]+exact[0])<1e-10)
    ref=[]
    for row,time in zip(e["rows"],(.008,.020,.032)):
        c=np.array(row["C"])
        require(abs(row["t"]-time)<1e-12 and c.shape==(2,2) and np.linalg.norm(c-c.T)<1e-11)
        require(np.max(abs(-np.log(np.linalg.eigvalsh(c)[::-1])/time-exact[:2]))<1e-9)
        ref.extend([c[0,0],c[0,1],c[1,1]])
    ref=np.array(ref+exact+exact+[0.]*3)
    center=np.array(m["main"]["center"])
    err=np.array(m["main"]["se"])
    require(center.shape==err.shape==(18,) and np.all(err>0) and np.all(np.isfinite(center+err)))
    alpha=.05
    tc=student.isf(alpha/(2*len(ref)),63)
    delta=center-ref
    check=np.abs(delta)<=tc*err+1e-9
    budget=(abs(delta[9:12])+tc*err[9:12])/np.abs(ref[9:12])
    return dict(tcrit=tc,reference=ref.tolist(),center=center.tolist(),se=err.tolist(),
                delta=delta.tolist(),z=(delta/err).tolist(),checks=check.tolist(),
                n_pass=int(check.sum()),budget=budget.tolist(),
                pass_gap=bool(check.all() and budget[-1]<=.01),
                pass_all=bool(check.all() and (budget<=.01).all()))

def test():
    e=dict(N=3,Ne=3,h=3.16,V0=9.5,V1=2.,E0=-1.,E1=2.,gap=3.,rows=[],diagnostics=dict(dim_scalar=2,
        angular_residual=0,eigen_residual=0,orthogonality=0,commutator=0,direct_residual=0))
    x=[]
    q=np.array([[.6,.8],[-.8,.6]])
    for t in (.008,.020,.032):
        c=q@np.diag(np.exp(np.array([1.,-2.])*t))@q.T
        e["rows"].append(dict(t=t,C=c.tolist()))
        x.extend([c[0,0],c[0,1],c[1,1]])
    m=dict(samples=8192,draws=8193,worst_condition=2.,worst_residual=1e-14,
           main=dict(center=x+[-1.,2.,3.]*2+[0.]*3,se=[.0001]*18))
    require(compare(m,e)["pass_all"])
    m["main"]["center"][1]+=.1
    require(not compare(m,e)["pass_gap"])
    m["main"]["center"][1]-=.1
    m["main"]["se"][11]=.05
    require(not compare(m,e)["pass_gap"])

if __name__=="__main__":
    if sys.argv[1:]==["--test"]:
        test()
    else:
        m,e=[json.loads(Path(f).read_text()) for f in sys.argv[1:]]
        out=compare(m,e)
        with open("comparison.json","x") as stream:
            json.dump(out,stream,allow_nan=False,indent=2)
