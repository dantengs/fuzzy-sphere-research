"""Only lo and hi enter this proposal. No numerical reference outside the public DMRG files."""
import argparse
from contextlib import contextmanager
import json
import math
import os
from pathlib import Path
import sys

from deploy import FOLDER, HERE, ROOT, WARM, digest, need, read, replay, review

sys.path[:0] = [str(HERE.parent/"calibration"), str(ROOT/"v0.3.0")]
sys.modules["fsdmrg.ed"] = None
import match
from scipy.interpolate import CubicHermiteSpline

DMRG = review.BASE/"calibration_n10/dmrg"
PROPOSAL = FOLDER/"proposal.json"
ORDER = ("vacuum", "current", "stress", "S")
VERSIONS = ("cold", "ab", "spin")
LEVELS = ("final", "pretail", "early")
TOL = 1.e-4


@contextmanager
def dmrg_cwd():
    before = Path.cwd()
    os.chdir(DMRG)
    try:
        yield
    finally:
        os.chdir(before)


def public(key, g, files):
    """Use the original schedule, source, readout and seed checks for one measured point."""
    need(key in ("lo", "hi", "confirm"), "unknown historical point")
    if key == "confirm":
        from deploy import CASES, confirm_gate
        need(key in CASES and CASES[key]["g"] == g, "unregistered holdout")
        confirm_gate(key, CASES[key])
    allowed = {f"{key}/{f}.json" for f in ("schedule", "pair", "pair-4", "current", "current-3",
                                           "current-4", "stress", "stress-3", "stress-4")}
    allowed.add("inputs.sha256")
    with dmrg_cwd():
        raw = {}
        levels = {k: match.point(10, key, g, raw, level=k) for k in LEVELS}
        need({Path(p).as_posix() for p in raw} == allowed, "unexpected calibration inputs")
        for p, h in raw.items():
            files[Path(p).as_posix()] = h
            if not p.endswith(".json") or p.endswith("schedule.json"):
                continue
            name = Path(p).stem
            role, _, generation = name.partition("-")
            data = read(p)
            count = 2 if role == "pair" else 1
            expected = int(generation) if generation else (6 if role == "pair" else 5)
            need(data["generation"] == expected and data["job"] == levels["final"]["jobs"][role]
                 and len(data["energy"]) == len(data["slope"]) == count
                 and all(math.isfinite(z) for z in data["energy"]+data["slope"]), "wrong cutoff readout")
    return levels


def replace_t(base, energy, slope):
    def ordered(k, t):
        return [t if role == "stress" else base[k][role] for role in ORDER]
    p = match.summary(base["g"], ordered("energy", energy), ordered("slope", slope))
    need(p["Delta_S"] == base["Delta_S"] and p["dDelta_S"] == base["dDelta_S"]
         and p["gap_J"] == base["gap_J"], "non-T channels changed")
    for k, field, x in (("F", "energy", energy), ("dF", "slope", slope)):
        need(abs((p[k]-base[k])-2*(x-base[field]["stress"])) < 1.e-12, "wrong T coefficient")
    return p


def rows(levels, receipt):
    """Primary curves, same-M sentinels, original early lower cutoff, and T-only changes."""
    base = levels["final"]
    reference = receipt["reference"]
    need(reference["g"] == base["g"] and base["jobs"]["stress"] == reference["job"]
         and reference["E"] == base["energy"]["stress"] and reference["slope"] == base["slope"]["stress"],
         "wrong same-point DMRG T reference")
    cases = {}
    for level, point in levels.items():
        cases[level] = {"cold": point}
        for method in review.METHODS:
            last = receipt[method]["rounds"][-1]
            cases[level][method] = replace_t(point, last["E"], last["slope"])
    cases["T_first"] = {}
    for method in review.METHODS:
        first = receipt[method]["rounds"][0]
        cases["T_first"][method] = replace_t(base, first["E"], first["slope"])
    for level in ("early", "pretail"):
        row = levels[level]
        cases["T_"+level] = {"cold": replace_t(base, row["energy"]["stress"], row["slope"]["stress"])}
    return cases


def evaluate(pair, g):
    """Independently interpolate each physical energy using its two fixed-state slopes."""
    a, b = pair
    need(a["g"] <= g <= b["g"], "extrapolation")
    def spline(k, dk):
        return CubicHermiteSpline([a["g"], b["g"]], [k(a), k(b)], [dk(a), dk(b)], extrapolate=False)
    channels = [spline(lambda p: p["energy"][k], lambda p: p["slope"][k]) for k in ORDER]
    out = match.summary(g, [float(s(g)) for s in channels], [float(s(g, 1)) for s in channels])
    f = spline(lambda p: p["F"], lambda p: p["dF"])
    need(abs(float(f(g))-out["F"]) < 1.e-12 and abs(float(f(g, 1))-out["dF"]) < 1.e-9,
         "inconsistent Hermite evaluation")
    return out


def fitted(pair):
    p = dict(rows=pair)
    if pair[0]["F"]*pair[1]["F"] >= 0:
        return dict(p, eligible=False, reason="no sign change")
    try:
        root = match.interpolate(pair)
    except ValueError as exc:
        if str(exc) not in ("ambiguous Hermite zero", "turning point in Hermite interpolant"):
            raise
        return dict(p, eligible=False, reason=str(exc))
    x = evaluate(pair, root["root"])
    need(abs(x["R"]) < 1.e-12 and abs(x["dF"]-root["dF"]) < 1.e-9, "inconsistent root")
    return dict(p, eligible=True, **root, predicted=x)


def warm_evidence(r):
    out = dict(job=r["job"], sha256=r["receipt_sha256"], node=r["allocation"]["node"],
               tests=r["tests"], speed_candidate=r["candidate"], ratios=r["ratios"])
    for method in review.METHODS:
        p = r[method]
        obs = p["measured"]
        out[method] = dict(parent=p["parent"], M=p["cap"], manifest=p["rounds"][-1]["manifest"],
                           drift=p["drift"], max_check=max(map(abs, p["difference"].values())),
                           max_transfer=max(map(abs, p["initial"]["difference"].values())),
                           measured={k: obs[k] for k in ("H", "slope", "L2", "C2")},
                           residual={k: obs[k+"_residual"] for k in ("H", "P", "L2", "C2")},
                           **{k: p[k] for k in ("solve", "check", "total", "breakdown")})
    return out


def prereqs():
    small = replay(FOLDER/"gate6-44771.tar.gz", "n6")
    old = [review.review(review.PROOFS/f"transfer{k}.tar.gz", repo=True)
           for k in ("6-a-44752", "8-a-44753", "10-a-44754", "10-b-44759")]
    review.compare_repeats(old)
    need(all(all(r["tests"].values()) for r in [small, *old]), "unqualified archived T data")
    delta = {}
    for method in review.METHODS:
        a, b = old[0][method], small[method]
        need(a["parent"] == b["parent"] and a["cap"] == b["cap"], "N6 changed parent")
        delta[method] = max(abs(x[k]-y[k]) for x, y in zip(a["rounds"], b["rounds"]) for k in review.LIMIT)
        need(delta[method] < 1.e-8, "N6 replay discrepancy")
    return dict(N6_max_abs=delta, sources={r["job"]: r["receipt_sha256"] for r in [small, *old]}), old[2:]


def endpoints():
    gates, (hi, repeat) = prereqs()
    lo = replay(FOLDER/"low10-44772.tar.gz", "lo")
    need(all(lo["tests"].values()), "unqualified low point")
    for method in review.METHODS:
        need(lo[method]["parent"] == hi[method]["parent"] and lo[method]["cap"] == hi[method]["cap"],
             "changed initial condition")
    files = {}
    a, b = [public(k, g, files) for k, g in zip(("lo", "hi"), match.ENDS[10])]
    left, right = rows(a, lo), rows(b, hi)
    left["repeat_hi"], right["repeat_hi"] = left["final"], rows(b, repeat)["final"]
    curves = {level: {v: fitted([p, right[level][v]]) for v, p in each.items()}
              for level, each in left.items()}
    need(curves["final"]["cold"]["eligible"], "historical zero not reproduced")
    need(all(p == "inputs.sha256" or p.split("/")[0] in ("lo", "hi") for p in files), "held-out leak")
    code = {Path(path).relative_to(ROOT).as_posix(): digest(path) for path in
            (Path(__file__).resolve(), HERE/"PLAN.md", HERE/"deploy.py", WARM/"review.py",
             Path(match.__file__).resolve(), ROOT/"v0.3.0/fsdmrg/summarize.py")}
    return dict(N=10, match_tolerance=TOL, prerequisites=gates, dmrg_sha256=files, analysis_sha256=code,
                warm={k: warm_evidence(x) for k, x in zip(("lo", "hi", "repeat_hi"), (lo, hi, repeat))},
                curves=curves)


def frozen(write=False):
    proposal = endpoints()
    if write:
        with PROPOSAL.open("x", encoding="utf8", newline="\n") as f:
            json.dump(proposal, f, indent=1, allow_nan=False)
            f.write("\n")
    need(read(PROPOSAL) == proposal, "changed endpoint prediction")
    return proposal


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seal", action="store_true")
    args = cli.parse_args()
    p = frozen(write=args.seal)
    print("SHA256", digest(PROPOSAL))
    for k, v in p["curves"].items():
        print(k, {method: a.get("root", a.get("reason")) for method, a in v.items()})
