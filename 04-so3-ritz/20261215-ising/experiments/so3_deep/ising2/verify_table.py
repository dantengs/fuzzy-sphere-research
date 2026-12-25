"""Independent readback of the Ising release. No scientific values printed."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import traceback
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
OUT=ROOT/"scratch/so3_ising2/benchmark2"
FIELDS="E0 Esigma Eepsilon ET gap_sigma gap_epsilon gap_T Delta_sigma Delta_epsilon".split()
LABEL="ib_check1"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def lock(path):
    b=path.read_bytes()
    assert b==subprocess.check_output(["git","--no-replace-objects","cat-file","blob",
                                      "HEAD:"+path.relative_to(ROOT).as_posix()],cwd=ROOT)
    return b


def near(a,b):
    assert math.isfinite(a) and math.isfinite(b) and math.isclose(a,b,abs_tol=2.e-10,rel_tol=2.e-10)


def verify_coords(y):
    assert len(y)==9 and min(y[4:])>0
    for k in (1,2,3):
        near(y[k]-y[0],y[k+3])
    for k in (4,5):
        near(3*y[k],y[6]*y[k+3])


def errors(r,m):
    a=r["deleted"]
    assert len(a)==m and len(r["value"])==18
    x=r["value"]
    for y in [x]+a:
        verify_coords(y[:9])
        verify_coords(y[9:])
    means=[math.fsum(col)/m for col in zip(*a)]
    dx=[[item-mean for item in col] for col,mean in zip(zip(*a),means)]
    cov=[[math.fsum(x*y for x,y in zip(i,j))*(m-1)/m for i in dx] for j in dx]
    for i in range(18):
        for k in range(18):
            near(r["covariance"][i][k],cov[i][k])
        error=math.sqrt(cov[i][i])
        bias=(means[i]-x[i])*(m-1)
        near(r["se"][i],error)
        near(r["bias"][i],bias)

    for base in (0,9):
        for i in (1,2):
            near(cov[base+3+i][base+6],cov[base+i][base+3]-cov[base][base+3]
                 -cov[base+i][base]+cov[base][base])


def independent_decision(a):
    """Independent readback alongside errors() and verify_coords().
    Static implementation only. No execution or real-data validation.
    """
    from collections import Counter

    if not __debug__:
        raise RuntimeError("assertions required")

    n, t, mc = a["n"], a["total"], a["mc"]
    ed, verdict = a["ed"], a["acceptance"]
    c = verdict["critical"]
    names = "E0 Esigma Eepsilon ET g_sigma g_epsilon g_T Delta_sigma Delta_epsilon".split()
    depths = ("primary", "diagnostic")
    channels = ("even_scalar", "odd_scalar", "even_tensor")
    failures = []

    def check(ok, code):
        if not ok:
            failures.append(code)

    def replay(x, y):
        assert math.isfinite(x) and math.isfinite(y)
        assert abs(x-y) <= 2e-9*(1+abs(y))

    def gaps(y, tag):
        assert len(y) == 9 and all(map(math.isfinite, y))
        for j in range(1, 4):
            g = y[j]-y[0]
            replay(y[j+3], g)
            check(g > 0 and y[j+3] > 0, f"positive_gap.{tag}.{names[j+3]}")
        if y[3] != y[0]:
            for j in (1, 2):
                replay(y[j+6], 3*(y[j]-y[0])/(y[3]-y[0]))

    # Student t CDF via the integral of cos(theta)**126.
    assert math.isfinite(c) and c > 0
    theta = math.atan(c/math.sqrt(127))
    term = math.sin(theta)*math.cos(theta)
    terms = [theta]
    for k in range(2, 127, 2):
        terms.append(term)
        term *= k/(k+1)*math.cos(theta)**2
    target = 1-0.05/450
    assert abs(0.5+math.fsum(terms)/math.pi-target) <= 32*math.ulp(target)

    assert type(n) is int and 4 <= n <= 8 and t["n"] == n
    h = Counter({(0, 0, 1): 1})
    for m in range(1-n, n, 2):
        for p in (-1, 1):
            h.update({(k+1, z+m, x*p): count
                      for (k, z, x), count in h.items() if k < n})
    dims = [h[n, 2*l, x]-h[n, 2*l+2, x]
            for l, x in ((0, 1), (0, -1), (2, 1))]
    shift = 9.5*(n*n//4)+6.32*n+1
    assert t["dims"] == dims
    assert t["steps"] == [math.ceil(q*shift) for q in (1.5, 2.5)]
    assert len(t["values"]) == len(t["ranks"]) == len(t["spans"]) == 2
    assert all(type(x) is int for row in
               [t["steps"], t["dims"], *t["ranks"], *t["spans"]] for x in row)
    for d, depth in enumerate(depths):
        assert len(t["ranks"][d]) == len(t["spans"][d]) == 3
        for j, width in enumerate((3, 2, 2)):
            rank, span = t["ranks"][d][j], t["spans"][d][j]
            tag = f"{depth}.{channels[j]}"
            assert 0 <= rank <= span <= min(dims[j], (t["steps"][d]+1)*width)
            check(rank == width, "retained_rank."+tag)
            if n >= 7:
                check(rank < dims[j], "retained_saturation."+tag)
            if n == 4 and j == 1:
                check(rank == dims[j], "control_saturation."+tag)

    groups = ("pool", "first", "second")
    pool, first, second = (mc[k] for k in groups)
    for key in groups:
        g = mc[key]
        m = 256 if key == "pool" else 128
        assert len(g["deleted"]) == m
        assert all(len(row) == 18 for row in
                   [g["value"], g["se"], g["bias"], *g["deleted"], *g["covariance"]])
        assert len(g["covariance"]) == 18
        assert all(g["se"][i] >= 0 and g["covariance"][i][i] >= 0
                   for i in range(18))
        errors(g, m)

    gaps(ed, "ed")
    scale = [ed[6]]*4 + list(map(abs, ed[4:]))
    sums = t["values"]
    for d, depth in enumerate(depths):
        b = 9*d
        gaps(sums[d], "sum."+depth)
        for key in groups:
            g = mc[key]
            tag = f"{key}.{depth}"
            gaps(g["value"][b:b+9], tag)
            for k, row in enumerate(g["deleted"]):
                gaps(row[b:b+9], f"{tag}.delete_{k}")
            check(g["value"][b+6] > 10*g["se"][b+6],
                  f"tensor_resolution.{tag}.g_T")
            for j, name in enumerate(names):
                i = b+j
                check(abs(g["bias"][i]) < 0.5*g["se"][i]+1e-8,
                      f"jackknife_bias.{tag}.{name}")

        for j, name in enumerate(names):
            i, tag = b+j, f"{depth}.{name}"
            x, s, e, r = pool["value"][i], sums[d][j], ed[j], scale[j]
            w = c*pool["se"][i]+1e-8
            check(abs(x-s) <= w, "sampling."+tag)
            check(w <= 0.015*r, "interval_width."+tag)
            check(abs(s-e) <= (0.020, 0.010)[d]*r, "trial_ed."+tag)
            check(abs(x-e)+w <= 0.050*r, "mc_ed."+tag)
            diff = first["value"][i]-second["value"][i]
            combined = math.hypot(first["se"][i], second["se"][i])
            check(abs(diff) <= c*combined+1e-8, "replica."+tag)
            if j < 4:
                check(s >= e, "variational."+tag)

    # Reconstruct paired errors directly from signed deletion contrasts.
    cov = pool["covariance"]
    centered, changes = [], []
    for j in range(9):
        change = pool["value"][j+9]-pool["value"][j]
        shifts = [(row[j+9]-row[j])-change for row in pool["deleted"]]
        mean = math.fsum(shifts)/256
        changes.append(change)
        centered.append([x-mean for x in shifts])
        replay(pool["bias"][j+9]-pool["bias"][j], 255*mean)

    for j, name in enumerate(names):
        for k in range(9):
            v = math.fsum(x*y for x, y in zip(centered[j], centered[k]))*(255/256)
            replay(cov[j+9][k+9]+cov[j][k]-cov[j+9][k]-cov[j][k+9], v)
        delta = sums[1][j]-sums[0][j]
        check(abs(delta) <= 0.015*scale[j], "trial_depth."+name)
        var = math.fsum(x*x for x in centered[j])*(255/256)
        assert math.isfinite(var)
        # Bound reduction-order roundoff. Never widen an acceptance interval.
        err = 260*math.ulp(var) if any(centered[j]) else 0.0
        discrepancy = abs(changes[j]-delta)
        lo = discrepancy <= c*math.sqrt(max(0.0, var-err))+1e-8
        hi = discrepancy <= c*math.sqrt(var+err)+1e-8
        if lo != hi:
            raise ValueError("ambiguous_paired_depth."+name)
        check(lo, "paired_depth."+name)
        if j < 4:
            check(delta <= 0, "nonincreasing."+name)

    # Exact ordered equality rejects unverifiable additional solver failures.
    if verdict["failures"] != failures or verdict["passed"] is not (not failures):
        raise ValueError("unverified_acceptance")


def readback(mode,expected):
    assert mode in ("pending","committed")
    stamp=HERE/"benchmark2.json"
    b=stamp.read_bytes() if mode=="pending" else lock(stamp)
    meta=json.loads(b)
    assert meta["schema"]=="ising-publication/2"
    assert meta["sources"]=={s:sha(lock(HERE/s)) for s in ("publish.py","verify_table.py","penalty.py")}
    blob=(OUT/"Ising-MC-ED.zip").read_bytes()
    assert sha(blob)==meta["archive"]==expected
    jobs={"ibverify"}|{"ib"+k+str(n) for n in range(4,9) for k in "str"}
    raw={"raw/"+k+".json" for k in jobs}
    docs={"plan.md","plan.json","records/ib1.json","records/ib_check1.json","reviews/numerical.md",
          "reviews/technical.md","reviews/ib_check1.md","reviews/ib_check1.json",
          "proofs/ib_check1.json","proofs/penalty_ib_check1.json"}
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        assert z.namelist()==sorted(raw|docs|{"comparison.csv"})
        files={k:z.read(k) for k in z.namelist()}
    assert meta["members"]=={k:sha(v) for k,v in files.items()}
    for k in docs:
        assert files[k]==lock(HERE/k)
    proof=json.loads(files["proofs/ib_check1.json"])
    review=json.loads(files["reviews/ib_check1.json"])
    assert review==dict(stage=LABEL,cleared=True,proof=sha(files["proofs/ib_check1.json"]),
                        review_sha256=sha(files["reviews/ib_check1.md"]))
    penalty=json.loads(files["proofs/penalty_ib_check1.json"])
    assert penalty["stage"]==LABEL and penalty["verified"] is True
    assert sha(files["proofs/penalty_ib_check1.json"]).encode() in files["reviews/ib_check1.md"]
    for k,v in {**proof["sources"],**penalty["sources"]}.items():
        assert sha(lock(ROOT/k))==v
    assert proof["verified"] is True and set(proof["jobs"])==set(jobs)
    for k in jobs:
        assert sha(files["raw/"+k+".json"])==proof["jobs"][k]["sha256"]
    test=json.loads(files["raw/ibverify.json"])
    campaign={k:json.loads(files["raw/"+k+".json"]) for k in jobs-{"ibverify"}}
    assert test["verified"] is True and test["calibration"]==proof["calibration"]
    assert test["inputs"]=={k:proof["jobs"][k]["sha256"] for k in campaign}
    assert test["measurements"]=={k:t["measurements"] for k,t in campaign.items()}
    assert files["comparison.csv"]==(OUT/"comparison.csv").read_bytes()
    rows=csv.reader(io.StringIO(files["comparison.csv"].decode("utf-8-sig")))
    assert next(rows)==("N depth role quantity MC SE trial_sum ED MC_minus_sum sum_minus_ED MC_minus_ED "
                         "MC_minus_sum_over_SE JK_bias replica1 replica2 width size_pass size_flags "
                         "sector_dims retained span").split()
    assert [a["n"] for a in test["assessments"]]==list(range(4,9))
    count=0
    for a in test["assessments"]:
        n=a["n"]
        t=a["total"]
        assert campaign["ibt"+str(n)]["rows"]==[t]
        assert campaign["ibs"+str(n)]["rows"]==[a["sample"]]
        assert {k:v for k,v in t.items() if k!="values"}==a["sample"]
        verify_coords(a["ed"])
        s=a["mc"]
        for k in ("first","second","pool"):
            errors(s[k],256 if k=="pool" else 128)
        independent_decision(a)
        v=a["acceptance"]
        assert v["passed"] is (not v["failures"]) and v["critical"]>0
        for d in (0,1):
            verify_coords(t["values"][d])
            for j in range(9):
                r=next(rows)
                i=9*d+j
                assert r[:4]==[str(n),str(t["steps"][d]),("primary","diagnostic")[d],FIELDS[j]]
                pool=s["pool"]
                x,e,value,exact=pool["value"][i],pool["se"][i],t["values"][d][j],a["ed"][j]
                assert r[4:11]==list(map(str,[x,e,value,exact,x-value,value-exact,x-exact]))
                assert r[11]==("" if e<=1.e-9 else str((x-value)/e))
                assert r[12:17]==list(map(str,[pool["bias"][i],s["first"]["value"][i],
                                    s["second"]["value"][i],v["critical"]*e+1.e-8,int(v["passed"])]))
                assert r[17]=="|".join(v["failures"])
                assert [[int(k) for k in z.split("/")] for z in r[18:]]==[
                    t["dims"],t["ranks"][d],t["spans"][d]]
                count+=1
    assert next(rows,None) is None and count==90 and stamp.read_bytes()==b
    assert sha((OUT/"Ising-MC-ED.zip").read_bytes())==expected
    print("PASS Ising",mode,count,2560,expected)


if __name__=="__main__":
    try:
        if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
            raise RuntimeError()
        readback(*sys.argv[1:])
    except BaseException as exc:
        print("BLOCKED",type(exc).__name__,[f.lineno for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
