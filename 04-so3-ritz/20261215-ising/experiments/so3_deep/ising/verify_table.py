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
OUT=ROOT/"scratch/so3_ising/benchmark1"
FIELDS="E0 Esigma Eepsilon ET gap_sigma gap_epsilon gap_T Delta_sigma Delta_epsilon".split()
LABEL="ic_check1"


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
    assert len(a)==m and r["end"]-r["start"]==m
    x=r["value"]
    for y in [x]+a:
        verify_coords(y)
    means=[math.fsum(col)/m for col in zip(*a)]
    dx=[[item-mean for item in col] for col,mean in zip(zip(*a),means)]
    cov=[[math.fsum(x*y for x,y in zip(i,j))*(m-1)/m for i in dx] for j in dx]
    notes=[]
    for i in range(9):
        for k in range(9):
            near(r["cov"][i][k],cov[i][k])
        error=math.sqrt(cov[i][i])
        bias=(means[i]-x[i])*(m-1)
        near(r["se"][i],error)
        near(r["bias"][i],bias)
        if abs(bias)>error/2+1.e-9:
            notes.append("BIAS_"+str(i))
        if error<=1.e-9:
            notes.append("FLOOR_"+str(i))
    # Check the common vacuum and cross-gap covariance.
    for i in (1,2):
        near(cov[3+i][6],cov[i][3]-cov[0][3]-cov[i][0]+cov[0][0])
    if x[6]<=5*math.sqrt(cov[6][6]):
        notes.insert(0,"LOW_DENOMINATOR")
    assert r["flags"]==notes


def readback(mode,expected):
    assert mode in ("pending","committed")
    stamp=HERE/"benchmark1.json"
    b=stamp.read_bytes() if mode=="pending" else lock(stamp)
    meta=json.loads(b)
    assert meta["schema"]=="ising-publication/1"
    assert meta["sources"]=={s:sha(lock(HERE/s)) for s in ("publish.py","verify_table.py","penalty.py")}
    blob=(OUT/"Ising-MC-ED.zip").read_bytes()
    assert sha(blob)==meta["archive"]==expected
    jobs=("ics1","icr1","icverify")
    raw={"raw/"+k+".json" for k in jobs}
    docs={"plan.md","plan.json","records/ic1.json","records/ic_check1.json","reviews/numerical.md",
          "reviews/technical.md","reviews/ic_check1.md","reviews/ic_check1.json",
          "proofs/ic_check1.json","proofs/penalty_ic_check1.json"}
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        assert z.namelist()==sorted(raw|docs|{"comparison.csv"})
        files={k:z.read(k) for k in z.namelist()}
    assert meta["members"]=={k:sha(v) for k,v in files.items()}
    for k in docs:
        assert files[k]==lock(HERE/k)
    proof=json.loads(files["proofs/ic_check1.json"])
    review=json.loads(files["reviews/ic_check1.json"])
    assert review==dict(stage=LABEL,cleared=True,proof=sha(files["proofs/ic_check1.json"]),
                        review_sha256=sha(files["reviews/ic_check1.md"]))
    penalty=json.loads(files["proofs/penalty_ic_check1.json"])
    assert penalty["stage"]==LABEL and penalty["verified"] is True
    assert sha(files["proofs/penalty_ic_check1.json"]).encode() in files["reviews/ic_check1.md"]
    for k,v in {**proof["sources"],**penalty["sources"]}.items():
        assert sha(lock(ROOT/k))==v
    assert proof["verified"] is True and set(proof["jobs"])==set(jobs)
    for k in jobs:
        assert sha(files["raw/"+k+".json"])==proof["jobs"][k]["sha256"]
    samp,ref,test=[json.loads(files["raw/"+k+".json"]) for k in jobs]
    assert test["verified"] is True and test["calibration"]==proof["calibration"]
    assert test["inputs"]=={k:proof["jobs"][k]["sha256"] for k in jobs[:2]}
    assert test["measurements"]=={k:t["measurements"] for k,t in zip(jobs,(samp,ref))}
    assert files["comparison.csv"]==(OUT/"comparison.csv").read_bytes()
    rows=csv.reader(io.StringIO(files["comparison.csv"].decode("utf-8-sig")))
    assert next(rows)=="N depth role quantity MC SE trial_sum ED MC_minus_sum sum_minus_ED MC_minus_ED MC_minus_sum_over_SE JK_bias replica1 replica2 warnings".split()
    assert [a["n"] for a in samp["rows"]]==[a["n"] for a in test["assessments"]]==[4,5,6]
    count=0
    for y,a in zip(samp["rows"],test["assessments"]):
        verify_coords(a["ed"])
        assert [u["depth"] for u in y["levels"]]==[u["depth"] for u in a["population"]]==[3,6]
        for rec,control in zip(y["levels"],a["population"]):
            depth=rec["depth"]
            verify_coords(control["total"])
            main,first,second=(rec[k] for k in ("pool","first","second"))
            for s,i,j in ((main,0,128),(first,0,64),(second,64,128)):
                assert (s["start"],s["end"])==(i,j)
                errors(s,j-i)
            diffs=[]
            for i,quantity in enumerate(FIELDS):
                fields=next(rows)
                count+=1
                assert len(fields)==16 and fields[:4]==[str(y["n"]),str(depth),
                    "diagnostic" if depth==6 else "primary",quantity]
                x,se,z,e=main["value"][i],main["se"][i],control["total"][i],a["ed"][i]
                if i<4:
                    assert z+2.e-9>=e
                if abs(first["value"][i]-second["value"][i])>4*math.hypot(first["se"][i],second["se"][i])+1.e-9:
                    diffs.append(i)
                values=[x,se,z,e,x-z,z-e,x-e,(x-z)/se if se>1.e-9 else None,
                        main["bias"][i],first["value"][i],second["value"][i]]
                assert fields[4:15]==["" if v is None else str(v) for v in values]
                messages=[]
                for k in ("pool","first","second"):
                    for warning in rec[k]["flags"]:
                        if warning=="LOW_DENOMINATOR" and i>6:
                            messages.append(k+"_low_denominator")
                        if warning in ("BIAS_"+str(i),"FLOOR_"+str(i)):
                            messages.append(k+"_"+warning.split("_")[0].lower())
                if i in diffs:
                    messages.append("replica_disagreement")
                assert fields[15]=="|".join(messages)
            assert diffs==rec["discord"]
    assert next(rows,None) is None and count==54 and stamp.read_bytes()==b
    assert sha((OUT/"Ising-MC-ED.zip").read_bytes())==expected
    print("PASS Ising",mode,count,1536,expected)


if __name__=="__main__":
    try:
        if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
            raise RuntimeError()
        readback(*sys.argv[1:])
    except BaseException as exc:
        print("BLOCKED",type(exc).__name__,[f.lineno for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
