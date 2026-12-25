"""Two-ended DMRG proposal and cold confirmation. No ED data enter this program."""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
from fsdmrg.summarize import current_dimension

ENDS = {6: (.860, .862), 10: (.9431, .9441)}


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def summary(g, energy, slope):
    q, j, t, s = energy
    dq, dj, dt, ds = slope
    D = j-q
    F = (q-j)+2*(t-j)
    dF = (dq-dj)+2*(dt-dj)
    R = F/D
    scale = 2/D
    e = dict(vacuum=q, current=j, stress=t, S=s)
    delta = current_dimension(e)
    need(D > 0 and t > q and s > q and abs(R-(current_dimension(e,"stress")-3)) < 1e-12,
         "inconsistent scaling convention")
    return dict(g=g, energy=e, slope=dict(zip(e,slope)), gap_J=D, gap_T=t-q, gap_S=s-q,
                alpha=scale, F=F, dF=dF, R=R, dR=(dF-R*(dj-dq))/D, Delta_T=R+3,
                Delta_S=delta, dDelta_S=(2*(ds-dq)-delta*(dj-dq))/D)


def point(n, name, g, files, level="final", wider=False):
    def load(p):
        files[str(p)] = digest(p)
        return json.loads(p.read_text())
    energies, slopes, jobs = [], [], {}
    source = (Path(name) if n == 6 else Path("."))/"inputs.sha256"
    files[str(source)] = digest(source)
    for role in ("pair", "current", "stress"):
        label = "wider" if wider and role == "pair" else name
        directory = Path(label)/"pilot" if n == 6 else Path(label)
        sched = load(directory/"schedule.json")
        need(sched["g"] == g and sched["N"] == n and
             sched["seed"] == 1200702+n*10000+(10000 if name == "confirm" else 0),
             "wrong schedule or seed")
        suffix = {"final": "", "early": "-4" if role == "pair" else "-3",
                  "pretail": "" if role == "pair" else "-4"}[level]
        r = load(directory/(role+suffix+".json"))
        need(r["role"] == role and r["N"] == n and r["g"] == g and r["passed"] and
             r["point"] == ("pilot" if n == 6 else label) and r["source"] == digest(source)
             and r["energy_error"] < 1e-8 and (n == 10 or r["slope_check"] < 1e-8),
             "unverified sample")
        jobs[role] = r["job"]
        energies += r["energy"]
        slopes += r["slope"]
    # observed order is 0, S, J, T
    order = [0,2,3,1]
    row = summary(g, [energies[i] for i in order], [slopes[i] for i in order])
    return dict(row, jobs=jobs)


def interpolate(rows):
    (a,b), (fa,fb), (da,db) = ([p[k] for p in rows] for k in ("g","F","dF"))
    need(a < b and fa*fb < 0, "no sign change")
    h = b-a
    secant = a-fa*h/(fb-fa)
    spline = CubicHermiteSpline([a,b],[fa,fb],[da,db],extrapolate=False)
    roots = spline.roots(extrapolate=False)
    need(len(roots) == 1 and a < roots[0] < b, "ambiguous Hermite zero")
    root = float(roots[0])
    def polynomial(x):
        t = (x-a)/h
        return ((1+2*t)*fa+t*h*da)*(1-t)**2+((3-2*t)*fb+(t-1)*h*db)*t**2
    check = brentq(polynomial,a,b,xtol=1e-15)
    need(abs(root-check) < 2e-13 and abs(polynomial(root)) < 1e-12, "inconsistent roots")
    extrema = [a,b,*spline.derivative(2).roots(extrapolate=False)]
    slopes = [float(spline(x,1)) for x in extrema if math.isfinite(x)]
    need(all((fb-fa)*s > 0 for s in slopes), "turning point in Hermite interpolant")
    return dict(root=root, secant=secant, independent=check, chord=(fb-fa)/h,
                derivative_extrema=slopes, dF=float(spline(root,1)), width=h)


def main(n, mode):
    files = {"match.py": digest("match.py")}
    data = dict(N=n, files=files)
    if n == 10:
        data["source"] = digest("inputs.sha256")
    levels = ("final", "early", "pretail") if n == 10 else ("final",)
    if mode == "predict":
        out = Path("proposal.json")
        for level in levels:
            rows = [point(n, label, g, files, level) for label,g in zip(("lo","hi"), ENDS[n])]
            data[level] = dict(rows=rows)
            if level == "final" or rows[0]["F"]*rows[1]["F"] < 0:
                data[level].update(interpolate(rows))
        data["root"] = data["final"]["root"]
        if n == 10:
            drift = [max(abs(data[k]["rows"][i]["F"]-r["F"]) for k in levels[1:])
                     for i,r in enumerate(data["final"]["rows"])]
            data["drift_F"] = drift
            data["sign_stability"] = all(abs(r["F"]) > d for r,d in zip(data["final"]["rows"],drift))
        print("HERMITE", data["root"], "SECANT", data["final"]["secant"])
    else:
        need(mode == "confirm", "unsupported action")
        out = Path("confirmation.json")
        frozen = json.loads(Path("proposal.json").read_text())
        need(frozen["N"] == n and all(digest(p)==h for p,h in frozen["files"].items()),
             "changed proposal inputs")
        files["proposal.json"] = digest("proposal.json")
        g = frozen["root"]
        for level in levels:
            data[level] = point(n, "confirm", g, files, level)
        if n == 10:
            data["wider"] = point(n, "confirm", g, files, wider=True)
        data["spectral_match"] = abs(data["final"]["R"]) <= (1e-5 if n == 6 else 1e-4)
        print("CONFIRM",data["final"])
    encoded = json.dumps(data, allow_nan=False, indent=1)
    with out.open("x") as fh:
        fh.write(encoded+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
