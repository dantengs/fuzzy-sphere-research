"""Independent nesting, flags, sensitivity and ratio reconstruction.

Runs inside the authenticated reader. Never exports values or physical flags.
"""
from pathlib import Path
import json
import subprocess
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from proof import REMOTE, offline, verify, slurm_reader
from campaign import ROOT, PARENT, PREFIX, d, git, require, digest


CHECK = r"""
from math import isfinite, isclose
raw, evidence = read_job(review,label)
assert sha(raw)==expected
audit=json.loads(raw)
assert audit["verified"] is True and audit["calibration"]==calibration
assert [r["n"] for r in audit["assessments"]]==audit["sizes"]==sizes
def close(a,b):
    if a is None or b is None:
        assert a is b
    else:
        assert isfinite(a) and isfinite(b) and isclose(a,b,rel_tol=1.e-12,abs_tol=1.e-12)

def different(x,y):
    if x is None or y is None:
        return x is not y
    return abs(x-y)>=1.e-6*max(1.,abs(x),abs(y))

def identity(x):
    return tuple(x.get(k) for k in ("kind","mode","leg","depth","cut"))

for entry in audit["assessments"]:
    records={identity(x):x for x in entry["rows"]}
    assert len(records)==len(entry["rows"])
    for (kind,mode,leg,depth,cut),row in records.items():
        ch=row["channels"]
        est=row["estimates"]
        base=records[kind,mode,0 if leg is not None else None,depth,1.e-8]
        flags=[]
        sensitivity=[]
        for k in ("S","J","T"):
            got=ch[k]
            ev=got["energy"]
            assert all(isfinite(e) for e in ev)
            assert len(ev)==min(got["rank"],2 if k=="S" else 1)>0 and ev==sorted(ev)
            tag=got["flags"]
            assert len(tag)==len(set(tag))
            assert ("MISSING" in tag)==(len(ev)<(2 if k=="S" else 1))
            for i,item in enumerate(got["metrics"]):
                near=any(abs(x-item["bound"])<=.01*item["bound"] for x in item["values"])
                assert ("METRIC_EDGE_"+str(i) in tag)==near
            for i,count in enumerate(got["added"]):
                assert ("DEFLATED_"+str(i) in tag)==(count<(2 if k=="S" else 1))
            if mode:
                # Assert the direct parent bound for every mode including
                # split. Never compose tolerances through the inside space.
                assert got["variance"] is None
                for parent_mode in (("inside","parent") if mode=="split" else ("parent",)):
                    older=records[None,parent_mode,leg,None,cut]["channels"][k]
                    assert got["rank"]>=older["rank"]
                    for i,e in enumerate(older["energy"]):
                        assert ev[i]<=e+1.e-6
                        if parent_mode==("inside" if mode=="split" else "parent"):
                            assert ("UP_ROUNDOFF_"+str(i) in tag)==(ev[i]>e+1.e-8)
                        elif ev[i]>e+1.e-8:
                            # An additional physical flag cannot be ignored.
                            assert "UP_ROUNDOFF_"+str(i) in tag
            else:
                assert len(got["variance"])==len(ev)
                for i,x in enumerate(got["variance"]):
                    assert isfinite(x)
                    assert ("ROUNDING_K_"+str(i) in tag)==(-1.e-7<=x<0)
                    assert ("NEGATIVE_K_"+str(i) in tag)==(x< -1.e-7)
                if depth>1:
                    old=records[kind,None,leg,depth-1,cut]["channels"][k]
                    for i,(x,y) in enumerate(zip(ev,old["energy"])):
                        assert ("NONNESTED_"+str(i) in tag)==(x>y+1.e-7)
            flags.extend(k+"_"+v for v in tag)
            a=base["channels"][k]
            if (a["rank"],a["added"])!=(got["rank"],got["added"]):
                sensitivity.append(k+"_RANK")
            for name,code in [("energy","E"),("variance","K")]:
                for i,(x,y) in enumerate(zip(a[name] or [],got[name] or [])):
                    if different(x,y):
                        sensitivity.append(k+"_"+code+"_"+str(i))
        scalar=ch["S"]["energy"]
        vacuum=scalar[0]
        s=scalar[1]-vacuum if len(scalar)==2 else None
        j=ch["J"]["energy"][0]-vacuum
        t=ch["T"]["energy"][0]-vacuum
        for k,val in zip("SJT",(s,j,t)):
            if val is None or val<=0:
                flags.append(k+"_GAP")
        assert est["flags"]==flags
        close(est["vacuum"],vacuum)
        valid=s is not None and s>0
        for key,ref in [("s",s),("j",j),("t",t),
                        ("DeltaS_J",(s/j)*2 if valid and j>0 else None),
                        ("DeltaS_T",(s/t)*3 if valid and t>0 else None),
                        ("ratio",(t/j)*(2/3) if j>0 and t>0 else None)]:
            close(est[key],ref)
            if different(est[key],base["estimates"][key]):
                sensitivity.append(key)
        assert row["sensitivity"]==sensitivity
print("NESTED VERIFIED")
"""


def check(stage,live=True):
    plan = d.read(HERE/"plan.json")
    spec = plan["stages"][stage]
    require("source" in spec)
    label, = spec["jobs"]
    sizes = spec["jobs"][label]["cases"]["sizes"]
    path = HERE/"proofs"/(stage+".json")
    proof = d.read(path)
    require(proof["stage"]==stage and proof["verified"] is True)
    names = [path, HERE/"check_nested.py"]
    bound = {}
    for p in names:
        key = p.relative_to(ROOT).as_posix()
        require(p.read_bytes()==git("cat-file","blob","HEAD:"+key))
        bound[key] = digest(p.read_bytes())
    if live:
        verify(stage)
        review,_ = offline(stage)
        args = dict(review=review,label=label,expected=proof["jobs"][label]["sha256"],
                    sizes=sizes,calibration=proof["calibration"])
        source = ("".join(k+"="+repr(v)+"\n" for k,v in args.items())+
                  REMOTE.split("raw, evidence = {}, {}")[0]+CHECK)
        cmd = slurm_reader(review["directory"])
        data = subprocess.run(["ssh",*d.SSH,d.TARGET,cmd],input=source.encode(),
                              capture_output=True,cwd=ROOT,check=True)
        require(data.stdout==b"NESTED VERIFIED\n")
    record = dict(stage=stage,nested_replay=True,sizes=sizes,sources=bound)
    receipt = HERE/"proofs"/("nested_"+stage+".json")
    if live and not receipt.exists():
        d.write(receipt,record)
    require(d.read(receipt)==record)
    return receipt


if __name__=="__main__":
    try:
        check(sys.argv[1])
        print("NESTING REPLAY VERIFIED",sys.argv[1])
    except BaseException:
        sys.exit("NESTING CHECK BLOCKED")
