"""N=5 one-time comparison. --validate touches only the MC prediction.

Units and row labels of the MC and ED snapshots must agree. No optimization,
reordering, residual cut or filling of invalid slots is performed here.
"""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import time

FIELDS = ("E", "E_se", "gap", "gap_se", "lambda", "lambda_se", "r2", "r2_se")
WINDOWS = ("point", "combined", "combined_disc", "gap_point", "gap_combined", "gap_combined_disc")
CONDITIONS = ("condition_G", "condition_A", "condition_B")


def require(ok):
    if not ok:
        raise ValueError("schema or source validation failed")


def obj(pairs):
    d = dict(pairs)
    require(len(d) == len(pairs))
    return d


def read(path):
    raw = Path(path).read_bytes()
    value = json.loads(raw, object_pairs_hook=obj, parse_constant=lambda _:require(False))
    return value, hashlib.sha256(raw).hexdigest()


def write(path, value):
    with open(path, "x") as stream:
        json.dump(value, stream, allow_nan=False, ensure_ascii=True, indent=2)
        stream.write("\n")


def number(x):
    return type(x) in (int, float) and math.isfinite(x)


def grid(x, cols, missing=False):
    return (len(x) == 5 and all(len(row) == cols and
            all(number(v) or (missing and v is None) for v in row) for row in x))


def verify_common(src):
    require((src["theta"], src["a"], src["E_star"]) == (.01, .02, 0))
    require([o["m"] for o in src["orders"]] == [1, 2])


def nullable(x):
    return x is None or number(x)


def verify_mc(mc):
    verify_common(mc)
    require(mc["samples"] == 8192 and grid(mc["C"],3,True) and grid(mc["C_se"],3,True))
    for o in mc["orders"]:
        d = 2*o["m"]
        require(type(o["valid"]) is bool and len(o["levels"]) == d)
        require(all(nullable(o[k]) for k in CONDITIONS))
        for j, row in enumerate(o["levels"]):
            require(row["j"] == j and type(row["valid"]) is bool)
            require(all(nullable(row[k]) for k in FIELDS))
            require(all(row[k] is None or row[k]>=0 for k in FIELDS if k.endswith("_se")))
            if row["u"] is not None:
                require(len(row["u"]) == d and all(number(x) for x in row["u"]))
            if row["E"] is not None:
                require(number(row["lambda"]) and row["lambda"]>0)
            for k in WINDOWS:
                if row[k] is None:
                    continue
                lo, hi = row[k]
                require(nullable(lo) and nullable(hi))
                require(lo is None or hi is None or lo<=hi)
                if not k.startswith("gap_"):
                    require(row["E"] is not None)
            if row["r2"] is None or row["r2"] < 0:
                require(row["point"] is None)


def verify_ed(ed):
    verify_common(ed)
    e = ed["energies"]
    n = ed["diagnostics"]["dim_scalar"]
    require(ed["n"] == 5 and grid(ed["C"],3))
    require(len(e)==n and len(ed["gaps"])==n and all(number(v) for v in e))
    require(sorted(e)==e and ed["diagnostics"]["eigen_residual"]>=0)
    for x,g in zip(e,ed["gaps"]):
        require(abs(g-(x-e[0])) < 1.e-10)
    for o in ed["orders"]:
        d = 2*o["m"]
        require(len(o["levels"])==o["rank"]<=d)
        require(all(nullable(o[k]) for k in CONDITIONS))
        require(len(o["W"])==n and all(len(x)==d and all(number(v) for v in x) for x in o["W"]))
        for j,row in enumerate(o["levels"]):
            require(row["j"] == j and all(number(row[k]) for k in ("E","gap","lambda","r2")))
            require(row["lambda"]>0 and row["r2"]>=0)


def verify_replicates():
    expected = {(b,g,m,j) for b in range(-1,128) for g in range(3)
                for m in (1,2) for j in range(2*m)}
    with open("jackknife.tsv", newline="") as stream:
        for r in csv.DictReader(stream, delimiter="\t"):
            key = tuple(int(r[k]) for k in ("omitted_block","grid","m","j"))
            require(key in expected and r["valid"] in ("0","1"))
            expected.remove(key)
    require(not expected)


def difference(x, target, se=None):
    d = None if x is None or target is None else x-target
    return dict(delta=d, z=d/se if d is not None and se is not None and se>0 else None)


def contains(bounds, ref, j, tol):
    """Inclusive hits, unbounded ends, multiplicity and ED boundary flags."""
    if bounds is None:
        return dict(kind="unresolved", interval=None, same=None, any=None, ids=[],
                    boundary_ids=[], width=None)
    lo,hi = bounds
    low = -math.inf if lo is None else lo
    high = math.inf if hi is None else hi
    inside = [i for i,v in enumerate(ref) if low<=v<=high]
    near = [i for i,v in enumerate(ref) if min(abs(low-v),abs(high-v))<=tol]
    same = None if j>=len(ref) or j in near else j in inside
    at_least_one = True if set(inside)-set(near) else (None if near else False)
    kind = "bounded" if lo is not None and hi is not None else "unbounded"
    return dict(kind=kind, interval=bounds, same=same, any=at_least_one,
                ids=inside, boundary_ids=near, width=hi-lo if kind=="bounded" else None)


def fixed_vector(row, W, ed):
    # This calculation is performed only AFTER both estimators are locked.
    # Evaluate the original MC vector, without replacing it by the ED Ritz vector.
    if row["u"] is None or row["E"] is None:
        return None
    v = [math.fsum(x*y for x,y in zip(q,row["u"])) for q in W]
    den = math.fsum(x*x for x in v)
    if not den>0:
        return None
    w = [x*x/den for x in v]
    a, shift = ed["a"], ed["E_star"]
    l = [math.exp(-a*(e-shift)) for e in ed["energies"]]
    la = math.fsum(p*x for p,x in zip(w,l))
    def r2(mu):
        return math.fsum(p*(x-mu)**2 for p,x in zip(w,l))
    return dict(norm2=den, spectral_weights=w, rayleigh=la, E=shift-math.log(la)/a,
                r2_at_MC_lambda=r2(row["lambda"]), r2_at_rayleigh=r2(la))


def compare(mc, ed):
    verify_mc(mc)
    verify_ed(ed)
    e = ed["energies"]
    # A numerical boundary flag, not interval certification of floating-point ED.
    tol = ed["diagnostics"]["eigen_residual"] + 64*sys.float_info.epsilon*max(1.,*map(abs,e))
    rows = []
    conditioning = []
    for x,y in zip(mc["orders"], ed["orders"]):
        cond = {k:[x[k],y[k]] for k in CONDITIONS}
        conditioning.append(dict(m=x["m"], mc_valid=x["valid"], ref_rank=y["rank"], **cond))
        for r in x["levels"]:
            j = r["j"]
            ref = y["levels"][j] if j<y["rank"] else {}
            E = e[j] if j<len(e) else None
            gap = ed["gaps"][j] if j<len(e) else None
            valid = x["valid"] and r["valid"]
            z = dict(m=x["m"], j=j, valid=valid, true_E=E, true_gap=gap,
                     exact_ritz=ref, mc=r,
                     fixed_mc_vector=fixed_vector(r, y["W"], ed))
            for name,target in (("E",E),("gap",gap)):
                z[name+"_minus_ED"] = difference(r[name],target,r[name+"_se"])
                z[name+"_truncation"] = difference(ref.get(name),target)["delta"]
            for name in ("E","gap","lambda","r2"):
                z[name+"_minus_ritz"] = difference(r[name],ref.get(name),r[name+"_se"])
            for k in WINDOWS:
                is_gap = k.startswith("gap_")
                usable = valid and r.get(k+"_valid",True)
                z[k] = contains(r[k] if usable else None,
                                ed["gaps"] if is_gap else e,j,2*tol if is_gap else tol)
            rows.append(z)
    counts = {}
    for k in ("point", "combined", "combined_disc"):
        w = [z[k] for z in rows]
        counts[k] = dict(slots=len(w), unresolved=sum(v["kind"]=="unresolved" for v in w),
                         unbounded=sum(v["kind"]=="unbounded" for v in w),
                         bounded=sum(v["kind"]=="bounded" for v in w),
                         same_bounded=sum(v["same"] is True and v["kind"]=="bounded" for v in w),
                         any_bounded=sum(v["any"] is True and v["kind"]=="bounded" for v in w),
                         on_boundary=sum(bool(v["boundary_ids"]) for v in w))
    C = []
    for k in range(5):
        for b, label in enumerate(["00","01","11"]):
            val, se, target = mc["C"][k][b], mc["C_se"][k][b], ed["C"][k][b]
            C.append(dict(k=k, entry=label, mc=val, se=se, ed=target, **difference(val,target,se)))
    return dict(samples=mc["samples"], E_tolerance=tol, rows=rows, coverage=counts,
                conditioning=conditioning, C=C)

def test():
    # Manufactured comparator fixtures only. No target Hamiltonian.
    require(contains(None,[7,8],0,0)["same"] is None)
    require(contains([5,None],[8],0,0)["kind"]=="unbounded")
    require(contains([None,3],[8],0,0)["any"] is False)
    require(contains([5,7],[7],0,0)["same"] is None)
    require(contains([3,7],[2,4,4],0,0)["ids"]==[1,2])
    c = [[1., 0., 1.] for _ in range(5)]
    mc = dict(theta=.01, a=.02, E_star=0, samples=8192, C=c,C_se=c, orders=[])
    ed = dict(n=5,theta=.01,a=.02,E_star=0, C=c,orders=[],energies=[0.,2.,4.,6.],
              gaps=[0.,2.,4.,6.],diagnostics=dict(eigen_residual=0.,dim_scalar=4))
    for m in [1,2]:
        d = m*2
        eye = [[float(i==j) for j in range(d)] for i in range(4)]
        x = dict(m=m,valid=True,levels=[],condition_G=1.,condition_A=1.,condition_B=1.)
        y = dict(m=m,rank=d,levels=[],condition_G=1.,condition_A=1.,condition_B=1.,W=eye)
        for j in range(d):
            r = dict(j=j,E=2.*j,gap=2.*j,r2=.001)
            r["lambda"] = math.exp(-r["E"]*mc["a"])
            y["levels"].append(dict(r))
            r.update(E_se=.1,gap_se=.1,lambda_se=.01,r2_se=.01,
                     point=[r["E"]-.1,r["E"]+.1],combined=[r["E"]-1,r["E"]+1],
                     gap_point=None,gap_combined=None,combined_disc=None,
                     gap_combined_disc=None,valid=True,u=eye[j])
            x["levels"].append(r)
        mc["orders"].append(x)
        ed["orders"].append(y)
    mc["orders"][1]["levels"][2].update(r2=-.1,point=None,combined=[1.,None])
    mc["orders"][1]["levels"][3].update({k:None for k in FIELDS+WINDOWS+("u",)})
    mc["orders"][1]["levels"][3]["valid"] = False
    out = compare(mc,ed)
    require(out["coverage"]["point"]["same_bounded"]==4)
    require(out["coverage"]["combined"]["unbounded"]==1)
    require(out["rows"][0]["fixed_mc_vector"]["r2_at_MC_lambda"]==0)
    require(out["rows"][-1]["fixed_mc_vector"] is None)
    mc["orders"][0]["valid"] = False
    require(compare(mc,ed)["coverage"]["point"]["same_bounded"]==2)


if __name__=="__main__":
    if sys.argv[1:] == ["--test"]:
        test()
    elif len(sys.argv)==3 and sys.argv[1]=="--validate":
        data, sha = read(sys.argv[2])
        verify_mc(data)
        if sys.argv[2]=="synthetic.estimate.json":
            for case in ("estimate","negative","invalid"):
                fixture = read("synthetic."+case+".json")[0]
                require(fixture["synthetic"] is True)
                verify_mc(fixture)
                if case=="invalid":
                    require(not fixture["orders"][1]["valid"])
                if case=="negative":
                    require(any(r["r2"] is not None and r["r2"]<0 and r["point"] is None
                                for r in fixture["orders"][1]["levels"]))
        else:
            require(sys.argv[2]=="estimate.json" and data["synthetic"] is False)
            require(data["blocks"]==128 and data["confidence_z"]==3)
            verify_replicates()
        write("prediction.lock", {"validated_at_ns":time.time_ns(),
                                 "sha256":sha,"order_slots":[2,4]})
    else:
        require(len(sys.argv)==3)
        data, sha = read(sys.argv[1])
        lock,_ = read(Path(sys.argv[1]).with_name("prediction.lock"))
        require(lock["sha256"]==sha and data["synthetic"] is False)
        ref, refsha = read(sys.argv[2])
        result = compare(data,ref)
        result.update(estimate_sha256=sha,reference_sha256=refsha,
                      comparison_at_ns=time.time_ns())
        write("comparison.json",result)
