"""Synthetic regression and independent mpmath spot checks; no final classification."""
from pathlib import Path
import json
import hashlib
import math
import numpy as np
import mpmath as mp
from free_power import fit_free, predict

HERE=Path(__file__).resolve().parent


def mp_fit(ns,y,p,kind):
    ns=[mp.mpf(str(v)) for v in ns]; y=mp.matrix([mp.mpf(str(v)) for v in y])
    p=mp.mpf(p); nref=mp.exp(sum(mp.log(v) for v in ns)/len(ns))
    rows=[]
    for n in ns:
        x=nref/n; u=x-1; t=mp.log(x)
        if kind=="F3":
            q=t if p==0 else mp.expm1(p*t)/p
            rows.append([1,q])
        else:
            g=(u-t) if p==0 else (x*t-u) if p==1 else (mp.expm1(p*t)-p*u)/(p*(p-1))
            rows.append([1,u,g])
    X=mp.matrix(rows)
    theta,_=mp.qr_solve(X,y)
    r=y-X*theta; sse=sum(v*v for v in r)
    a=None if p==0 else theta[0]-theta[1]/p if kind=="F3" else theta[0]-theta[1]+theta[2]/p
    return sse,a,theta


def main():
    ns=np.arange(5.,12.)
    tests=[]
    for kind in ("F3","F4"):
        for p in (.5,1.7,3.,-.7):
            y=1.7+2.2/ns**p
            if kind=="F4": y=y+.8/ns
            r=fit_free(ns,y,kind,profile=True)
            assert abs(r["p"]-p)<3e-6,(kind,p,r["p"])
            assert abs(r["a"]-1.7)<3e-6,(kind,p,r["a"])
            assert np.max(abs(predict(r,ns)-y))<1e-8
            assert r["finite_limit"] == (p>0)
            tests.append(dict(kind=kind,true_p=p,fitted_p=r["p"],true_a=1.7,
                              fitted_a=r["a"],SSE=r["SSE"],passed=True))
    nref=np.exp(np.mean(np.log(ns)));x=nref/ns;u=x-1;t=np.log(x)
    for p,g in [(0.,u-t),(1.,x*t-u)]:
        y=1.3+.7*u+.4*g
        r=fit_free(ns,y,"F4",profile=True)
        assert np.max(abs(predict(r,ns)-y))<1e-9
        assert r["profile"]["accepts_zero" if p==0 else "accepts_one"]
        if p==0: assert r["profile"]["a_envelope_diagnostics"]["unbounded_or_undefined"]
        else: assert r["profile"]["a_envelope"][0] <= 1. <= r["profile"]["a_envelope"][1]
        tests.append(dict(kind="F4",true_confluent_p=p,fitted_p=r["p"],a=r["a"],
                          closure_profile_accepted=True,a_envelope=r["profile"]["a_envelope"],passed=True))
    # Numerical values near p=0/1 must agree with 90-digit divided differences.
    mp.mp.dps=90
    from free_power import _basis
    basis_checks=[]
    for p in [0.,1e-10,-1e-10,1.,1-1e-10,1+1e-10]:
        actual=_basis(t,p,"F4")[:,2]
        expected=[]
        for tt in t:
            tt=mp.mpf(str(tt));pp=mp.mpf(str(p));xx=mp.exp(tt);uu=xx-1
            g=(uu-tt) if pp==0 else (xx*tt-uu) if pp==1 else (mp.expm1(pp*tt)-pp*uu)/(pp*(pp-1))
            expected.append(float(g))
        err=float(np.max(abs(actual-np.array(expected))))
        assert err<1e-14,(p,err)
        basis_checks.append(dict(p=p,max_abs_error=err,passed=True))
    source=HERE/"inputs.json"
    data={s["id"]:s for s in json.loads(source.read_text(encoding="utf-8-sig"))["series"]}
    spot=[]
    for sid,label in [("S0003","leading S dimension"),("O001","SSS"),("O014","phi phi T via T insertion")]:
        series=data[sid]
        pairs=[(n,y,e) for n,y,e in zip(series["ns"],series["y"],series["eps"]) if n>=6]
        n,y,e=map(list,zip(*pairs))
        for kind in ("F3","F4"):
            r=fit_free(n,y,kind,eps=e,profile=True)
            p=mp.mpf(str(r["p"]))
            sse,a,_=mp_fit(n,y,p,kind)
            try:
                optimum=mp.findroot(lambda q:mp.diff(lambda z:mp_fit(n,y,z,kind)[0],q),
                                    (p-mp.mpf(".002"),p+mp.mpf(".002")),tol=mp.mpf("1e-35"),maxsteps=40)
                sseopt,aopt,_=mp_fit(n,y,optimum,kind)
                refined=dict(p=mp.nstr(optimum,35),a=mp.nstr(aopt,35),SSE=mp.nstr(sseopt,35),
                             abs_p_difference=float(abs(optimum-p)))
            except (ValueError,ZeroDivisionError) as exc:
                refined=dict(status="high_precision_stationarity_refinement_not_converged",reason=str(exc))
            sseerr=abs(float(sse)-r["SSE"])
            aerr=abs(float(a)-r["a"]) if a is not None and r["a"] is not None else None
            assert sseerr<1e-16,(sid,kind,sseerr)
            assert aerr is None or aerr<1e-8,(sid,kind,aerr)
            spot.append(dict(series_id=sid,label=label,kind=kind,Ns=n,p_float=r["p"],a_float=r["a"],
                             SSE_float=r["SSE"],mp_fixed_p_SSE=mp.nstr(sse,35),mp_fixed_p_a=mp.nstr(a,35),
                             absolute_SSE_difference=sseerr,absolute_a_difference=aerr,
                             mp_stationary_refinement=refined,passed=True))
    report=dict(schema="free-power-engine-checks-v1",engine_sha256=hashlib.sha256((HERE/"free_power.py").read_bytes()).hexdigest(),
                inputs_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),mpmath_digits=mp.mp.dps,
                synthetic=tests,confluent_basis=basis_checks,real_mpmath_spotchecks=spot,passed=True,
                scope="Numerical engine checks only. No final per-series stability classification.")
    (HERE/"free_power_engine_checks.json").write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"synthetic_passed":len(tests),"confluent_basis_passed":len(basis_checks),
                      "real_mpmath_passed":len(spot),"spotchecks":spot},ensure_ascii=False,indent=2))


if __name__=="__main__":main()
