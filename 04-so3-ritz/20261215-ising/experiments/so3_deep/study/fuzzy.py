"""Published ED is available only to this downstream comparison."""
import csv
from decimal import Decimal as D, localcontext
from hashlib import sha256
from io import BytesIO, StringIO
import json
import os
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
PUB=ROOT/"scratch/so3_diagnosis/public-v1/data.git"
REV="23c48b178b922accdf74025448b09fde3d67c31f"
NAME=("fuzzy_sphere/raw/scans/fixed_g_singlet_energies.csv",
      "comparison/fixed_coupling_singlet.csv","comparison/singlet_tuned.csv")
CAP=HERE.parent/"capped/capped1.json"
ITEMS=("E0","ES","EJ","s","j","delta")
NS=range(5,13)
SCANS=[D(x)/10 for x in [*range(3,21),30,100]]


def git(wd,*args):
    env={k:v for k,v in os.environ.items() if not k.upper().startswith("GIT_")}
    env.update(GIT_ALLOW_PROTOCOL="",GIT_NO_LAZY_FETCH="1",GIT_OPTIONAL_LOCKS="0")
    return subprocess.run(["git","--no-replace-objects","-c","protocol.allow=never",*args],
         cwd=wd,env=env,check=True,capture_output=True,timeout=30).stdout


def pin(path):
    data=path.read_bytes()
    assert data==git(ROOT,"cat-file","blob","HEAD:"+path.relative_to(ROOT).as_posix())
    return data


def sha(b):
    return sha256(b).hexdigest()


def rows(b):
    return list(csv.DictReader(StringIO(b.decode("utf-8-sig"))))


def write(tab):
    out=StringIO(newline="")
    writer=csv.DictWriter(out,fieldnames=list(tab[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(tab)
    return out.getvalue().encode("utf-8-sig")


def paper():
    assert PUB.resolve(strict=True)==PUB and git(PUB,"rev-parse","HEAD").decode().strip()==REV
    def blob(name):
        return git(PUB,"cat-file","blob",REV+":"+name)
    listed=blob("SHA256SUMS").decode("utf-8-sig").splitlines()
    inputs={}
    for p in NAME:
        key,=[v.split()[0] for v in listed if v.endswith("  "+p)]
        b=blob(p)
        assert sha(b)==key
        inputs[p]=b
    return inputs


def value(a,b,c):
    s,j=b-a,c-a
    assert s>0 and j>0 and all(x.is_finite() for x in (a,b,c))
    return dict(zip(ITEMS,(a,b,c,s,j,2*s/j)))


def compare(inputs):
    raw,shown,tuned=[rows(inputs[n]) for n in NAME]
    assert (len(raw),len(shown),len(tuned))==(160,192,8)
    grid={}
    for r in raw:
        k=int(r["N"]),D(r["g"])
        assert k not in grid
        grid[k]=value(*[D(r[t]) for t in ("E_E0","E_S","E_J")])
    assert set(grid)=={(n,g) for n in NS for g in SCANS}
    panels={}
    for r in shown:
        p,n,g=r["panel"],int(r["N"]),D(r["g"])
        assert p in ("a","b") and D(r["x"])==(g if p=="a" else n)
        assert (p,n,g) not in panels
        panels[p,n,g]=D(r["value"])
    assert set(panels)=={(p,n,x) for n in NS for p,v in
        (("a",SCANS[:18]),("b",[D(z) for z in (".3",".7","1","1.5","3","10")])) for x in v}
    tx=[]
    for n in NS:
        for g in SCANS:
            v=grid[n,g]
            a,b=[panels.get((p,n,g),"") for p in "ab"]
            diff=max(abs(x-v["delta"]) for x in (a,b) if x!="")
            tx.append(dict(N=n,g=g,**v,shown_a=a,shown_b=b,diff=diff,flag=int(diff>D("1e-7"))))
    adj=[]
    for r in sorted(tuned,key=lambda z:int(z["N"])):
        v=value(*[D(r[t]) for t in ("E0","E_S","E_J")])
        td=2*(D(r["E_stress"])-v["E0"])/v["j"]
        diff=max(abs(v["delta"]-D(r["Delta_S"])),abs(td-D(r["Delta_stress_check"])))
        adj.append(dict(N=int(r["N"]),g=D(r["g"]),**v,stress=td,diff=diff,flag=int(diff>D("1e-7"))))
    assert [r["N"] for r in adj]==list(NS)
    rec=json.loads(pin(CAP))
    b=(ROOT/"scratch/so3_capped/capped1/Capped-results.zip").read_bytes()
    assert sha(b)==rec["sha256"]
    with ZipFile(BytesIO(b)) as z:
        src=z.read("sources.json")
        assert sha(src)==rec["sources"]
        body=z.read("dimensions.csv")
        assert sha(body)==json.loads(src)["files"]["dimensions.csv"]
    comp=[]
    for n in NS:
        r,=[x for x in rows(body) if int(x["N"])==n and x["depth"]=="8" and D(x["cut"])==D("1e-8")]
        a=D(r["vacuum"])
        v=value(a,a+D(r["s"]),a+D(r["j"]))
        assert abs(v["delta"]-D(r["DeltaS_J"]))<D("1e-12")
        ref=grid[n,D(1)]
        out=dict(N=n)
        for k in ITEMS:
            out[k+"_ref"]=ref[k]
            out[k+"_var"]=v[k]
            out[k+"_error"]=v[k]-ref[k]
        out.update(s_term=2*out["s_error"]/v["j"],j_term=-ref["delta"]*out["j_error"]/v["j"],original_flags=r["flags"])
        assert abs(out["delta_error"]-out["s_term"]-out["j_term"])<D("1e-42")
        comp.append(out)
    return {"all-fixed.csv":write(tx),"tuned.csv":write(adj),"same-g.csv":write(comp)}


def main():
    assert git(ROOT,"branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    base=ROOT/"scratch/so3_diagnosis/fuzzy1"
    rec=HERE/"fuzzy1.json"
    assert not base.exists() and not rec.exists()
    inputs=paper()
    names=[CAP,*[HERE/k for k in ("fuzzy.md","fuzzy.py","verify_fuzzy.py")]]
    origin={p.relative_to(ROOT).as_posix():sha(pin(p)) for p in names}
    with localcontext() as ctx:
        ctx.prec=50
        files=compare(inputs)
    proof=dict(source_commit=REV,inputs={k:sha(v) for k,v in inputs.items()},
               sources=origin,output={k:sha(v) for k,v in files.items()})
    base.mkdir(exist_ok=False)
    for name,data in files.items():
        with (base/name).open("xb") as f:
            f.write(data)
    b=(json.dumps(proof,sort_keys=True,indent=2)+"\n").encode()
    with rec.open("xb") as f:
        f.write(b)
    print("SEALED fuzzy1",sha(b))


if __name__=="__main__":
    try:
        if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode):
            raise RuntimeError
        main()
    except BaseException as e:
        import traceback
        print("BLOCKED",type(e).__name__,[(Path(t.filename).name,t.lineno)
                 for t in traceback.extract_tb(e.__traceback__)])
        sys.exit(1)
