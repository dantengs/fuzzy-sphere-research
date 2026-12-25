"""Shift a resolved low-M bracket with one higher-M observation, without fitting to ED."""
from pathlib import Path
import json
import math
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"calibration"))
sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"v0.3.0"))
from match import interpolate, need


def corrected_trial(low, high, affine=False):
    """Only the fine endpoint and two coarse endpoints are available to this function."""
    need(len(low)==2, "two coarse endpoints needed")
    seen = [i for i,x in enumerate(low) if high["g"]==x["g"]]
    need(len(seen)==1, "different coupling or ambiguous endpoint")
    for p in (*low,high):
        need(all(math.isfinite(p[k]) for k in ("g","F")), "unusable observation")
    check_slopes = (*low,high) if affine or "dF" in high else low
    for p in check_slopes:
        need(math.isfinite(p.get("dF",math.nan)) and p["dF"]<0,
             "missing or unreliable derivative")
    original = interpolate(low)
    anchor = low[seen[0]]
    change = high["F"]-anchor["F"]
    slope = (high["dF"]-anchor["dF"]) if affine else 0.
    shifted = [dict(g=p["g"],F=p["F"]+change+(p["g"]-anchor["g"])*slope,
                    dF=p["dF"]+slope) for p in low]
    candidate = interpolate(shifted)
    return dict(status="prediction_only", low_g=original["root"], anchor_g=anchor["g"],
                shift_F=change, shift_dF=slope, predicted_endpoints=shifted,
                trial_g=candidate["root"], secant_g=candidate["secant"],
                shift_g=candidate["root"]-original["root"])


def stale_trial(g, F, gap, cached_dF, *, step, slope_radius, residual_limit):
    """Screen a local Newton proposal. A caller-supplied radius is conditional, not certified.

    For a local slope in cached_dF +/- slope_radius the extra *linearized* R
    mismatch from reusing that slope cannot exceed the reported value. This
    excludes errors in F, gap, state selection and curvature during relaxation.
    """
    args = (g,F,gap,cached_dF,step,slope_radius,residual_limit)
    need(all(math.isfinite(x) for x in args) and gap>0 and step>0 and
         slope_radius>=0 and residual_limit>0, "invalid scale or tolerance")
    need(cached_dF+slope_radius < -1e-6, "derivative interval not reliable")
    dg = -F/cached_dF
    need(abs(dg)<=step, "outside local step")
    extra = abs(dg)*slope_radius/gap
    need(extra<=residual_limit, "remeasure the slope")
    return dict(status="prediction_only",trial_g=g+dg,dg=dg,
                assumed_slope_radius=slope_radius,extra_linear_R=extra,
                extra_step=abs(dg)*slope_radius/(abs(cached_dF)-slope_radius))


def secant(left,right):
    a,b = left["g"],right["g"]
    y,z = left["F"],right["F"]
    need(all(math.isfinite(x) for x in (a,b,y,z)) and a<b and y>0 and z<0,
         "two-point sign check failed")
    g = a+(b-a)*y/(y-z)
    need(a<g<b, "not interior")
    return g


def shifted_secant(low, high):
    """Use only energy values where older runs have no intermediate slopes."""
    a,b = low
    need(high["g"] in (a["g"],b["g"]), "unmatched g")
    secant(a,b)
    change = high["F"]-(a if high["g"]==a["g"] else b)["F"]
    return secant(*[dict(p,F=p["F"]+change) for p in low])


if __name__=="__main__":
    def load(path):
        row = json.loads(Path(path).read_text())
        return row.get("point",row)
    left,right,anchor = (load(p) for p in sys.argv[1:])
    print(json.dumps(corrected_trial([left,right],anchor),allow_nan=False,indent=2))
