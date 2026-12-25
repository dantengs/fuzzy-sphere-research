"""Finite-size unit conversions after scalar, current and stress solves."""
from decimal import Decimal, localcontext, Context


def _read(x):
    y = Decimal(x)
    if not y.is_finite():
        raise ValueError("nonfinite energy")
    return y


def _compare(a,b):
    if abs(a-b)>Decimal("1e-43")*max(1,abs(a),abs(b)):
        raise ArithmeticError("baseline discrepancy")


def _report(gap,scale,protected):
    if gap is None:
        return (None,"MISSING_S")
    if scale is None:
        return (None,"MISSING_SCALE")
    if scale<=0:
        return (None,"NONPOSITIVE_SCALE")
    return (str(protected*gap/scale),"CONDITIONAL")


def _str(x):
    return None if x is None else str(x)


def calibration(n, levels, anchor):
    """Use the same N for both channels. Do not use any target to choose roots."""
    if n!=anchor["n"]:
        raise ValueError("cannot mix sizes")
    with localcontext(Context(prec=70)):
        def roots(key):
            return list(map(_read,levels[key]["roots"]))

        def base(key):
            return list(map(_read,anchor["roots"][key]))

        def subtract(a,b):
            return a[0]-b[0] if a and b else None

        v1,v2 = base("vac1"),base("vac2")
        j1,j2 = base("J1"),base("J2")
        t1,t2 = roots("stress1"),roots("stress2")
        if len(v1)!=1 or len(v2)!=(2 if n>=3 else 0) or len(t1)!=1:
            raise ArithmeticError("vacuum or stress rank")
        for name,previous in (("one",v1),("pair",v2),("stress1",base("T1"))):
            if previous:
                if len(roots(name))!=len(previous):
                    raise ArithmeticError("anchor branch")
                for a,b in zip(roots(name),previous):
                    _compare(a,b)
        scales = {"J2":subtract(j2,v2), "T2":subtract(t2,v2) if len(t2)==2 else None,
                  "J1":subtract(j1,v1), "T1":subtract(t1,v1)}
        for key in ("J2","J1","T1"):
            x = anchor["offsets"][key]
            if (x is None)!=(scales[key] is None):
                raise ArithmeticError("anchor missing scale")
            if x is not None:
                _compare(_read(x),scales[key])
        out = {}
        for name in ("pair","shared1","shared2","all1","all2"):
            values = roots(name)
            if not values or values!=sorted(values):
                raise ArithmeticError("Ritz ordering")
            e0 = values[0]
            gap = values[1]-e0 if len(values)>1 else None
            if gap is not None and gap<=0:
                raise ArithmeticError("unresolved scalar degeneracy")
            local = dict(scales, Jblock=subtract(j2,[e0]),
                         Tblock=subtract(t2,[e0]) if len(t2)==2 else None)
            calibrated = {key:_report(gap,x,2 if key.startswith("J") else 3)
                          for key,x in local.items()}
            out[name] = dict(vacuum=str(e0),s=_str(gap),
                             gaps={k:_str(x) for k,x in local.items()},
                             dimensions={k:v[0] for k,v in calibrated.items()},
                             flags={k:v[1] for k,v in calibrated.items()})
        for small,big in (("one","pair"),("pair","shared2"),("shared1","shared2"),
                          ("shared1","all1"),("all1","all2"),("shared2","all2"),
                          ("stress1","stress2")):
            if any(b>a+Decimal("1e-44") for a,b in zip(roots(small),roots(big))):
                raise ArithmeticError("nested-space interlacing")
        diagnostics = {}
        for j,t in (("J1","T1"),("J2","T2")):
            a,b = scales[j],scales[t]
            diagnostics[t+"_over_"+j] = str(2*b/(3*a)) if a and b and a>0 and b>0 else None
        return dict(n=n,spaces=out,scales=diagnostics)
