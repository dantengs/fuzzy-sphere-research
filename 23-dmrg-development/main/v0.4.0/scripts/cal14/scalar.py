"""Estimate the scalar at the matching condition. Fits take endpoints only, never a check point."""
import math
from pathlib import Path
import sys

from scipy.interpolate import CubicHermiteSpline

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"calibration"))
from budget import LABELS, digest, need, summary
from match import interpolate


def validate_point(row):
    """Reject a mixed-g row, stale scale, missing level or non-finite derivative."""
    e,d = [[row[name][k] for k in LABELS] for name in ("energy","slope")]
    g = row["g"]
    need(g>0 and all(math.isfinite(x) for x in (g,*e,*d)) and e[1]>e[0], "invalid energies")
    obs = summary(g,e,d)
    for k in ("Delta_S","Delta_T","R","F","dR","dF","dDelta_S","gap_J","gap_S","gap_T"):
        need(math.isfinite(row[k]) and abs(obs[k]-row[k])<1e-10,f"inconsistent measurement {k}")
    return obs


def same_pair(a,b):
    for key in ("N","source","M_pair","M_J","M_T"):
        need(a[key]==b[key],f"mixed endpoint {key}")
    need(all(row["labels"] and row["stable"] for row in (a,b)), "unconfirmed endpoints")
    return estimate(a["point"],b["point"])


def pair_functions(a,b):
    x,y = a["g"],b["g"]
    need(x<y, "reversed or duplicate g")
    u,v = a["Delta_S"],b["Delta_S"]
    spline = CubicHermiteSpline([x,y],[u,v],[a["dDelta_S"],b["dDelta_S"]],extrapolate=False)

    def at(g):
        need(x<=g<=y,"outside measured range")
        return u+(v-u)*(g-x)/(y-x), float(spline(g))
    return at


def intercept(a,b):
    """Only R and Y enter this estimator. No g*, energy derivative or root-finder."""
    r,s = a["R"],b["R"]
    need(r*s<0 and abs(s-r)>1e-12, "need two resolved opposite signs")
    return (s*a["Delta_S"]-r*b["Delta_S"])/(s-r)


def tangent(row):
    need(abs(row["dR"])>1e-8, "nearly singular response")
    return row["Delta_S"]-row["R"]*row["dDelta_S"]/row["dR"]


def estimate(left,right):
    """Only call after checking identity, precision and sign reliability separately."""
    a,b = map(validate_point,(left,right))
    linear = intercept(a,b)
    # Check both Hermite models used in the comparison. The two zeros need not coincide.
    fit = interpolate([a,b])
    fit_r = interpolate([dict(p,F=p["R"],dF=p["dR"]) for p in (a,b)])
    p,q = sorted((a,b),key=lambda r:r["R"])
    need(min(abs(p["dR"]),abs(q["dR"]))>1e-8,"nearly singular endpoint response")
    cubic = CubicHermiteSpline([p["R"],q["R"]],[p["Delta_S"],q["Delta_S"]],
                               [v["dDelta_S"]/v["dR"] for v in (p,q)],extrapolate=False)
    glin,gherm = pair_functions(a,b)(fit["root"])
    return dict(lo=a["g"],hi=b["g"],width=b["g"]-a["g"],R_lo=a["R"],R_hi=b["R"],
                S_lo=a["Delta_S"],S_hi=b["Delta_S"],dS_lo=a["dDelta_S"],dS_hi=b["dDelta_S"],
                slope_g=(b["Delta_S"]-a["Delta_S"])/(b["g"]-a["g"]),
                R_linear=linear,R_cubic=float(cubic(0)),lo_tangent=tangent(a),hi_tangent=tangent(b),
                g_F=fit["root"],g_R=fit_r["root"],g_linear=glin,g_cubic=gherm)


def assess(a,b,held):
    pred = estimate(a,b)
    obs = validate_point(held)
    need(pred["lo"]<obs["g"]<pred["hi"],"not a separate, interior measurement")
    y = obs["Delta_S"]
    linear,hermite = pair_functions(a,b)(obs["g"])
    delta = {f"err_{k}":pred[k]-y for k in ("R_linear","R_cubic","lo_tangent","hi_tangent",
                                           "g_linear","g_cubic")}
    return dict(pred,check_g=obs["g"],check_R=obs["R"],check_S=y,check_dS=obs["dDelta_S"],
                dg=pred["g_F"]-obs["g"],fixed_g_linear=linear-y,fixed_g_cubic=hermite-y,**delta)
