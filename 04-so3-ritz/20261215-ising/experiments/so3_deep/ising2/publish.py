"""Controlled release of approved, independently compared Ising calculations."""
import csv
import io
import json
from pathlib import Path
import sys
import traceback
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("isolated checks required")
sys.path.insert(0,str(Path(__file__).resolve().parent))
from proof import ROOT,HERE,SCRATCH,PREFIX,git,digest,verify

FIELDS=["E0","Esigma","Eepsilon","ET","gap_sigma","gap_epsilon","gap_T","Delta_sigma","Delta_epsilon"]
TAG="ib_check1"


def pin(name):
    data=(HERE/name).read_bytes()
    assert data==git("cat-file","blob","HEAD:"+PREFIX+name)
    return data


def rows(raw):
    audit=json.loads(raw["ibverify"])["assessments"]
    assert [a["n"] for a in audit]==[4,5,6,7,8]
    data=[["N","depth","role","quantity","MC","SE","trial_sum","ED","MC_minus_sum",
           "sum_minus_ED","MC_minus_ED","MC_minus_sum_over_SE","JK_bias",
           "replica1","replica2","width","size_pass","size_flags","sector_dims","retained","span"]]
    for a in audit:
        r=a["total"]
        verdict=a["acceptance"]
        pop=a["mc"]["pool"]
        for d,depth in enumerate(r["steps"]):
            for k,name in enumerate(FIELDS):
                i=9*d+k
                x,se=pop["value"][i],pop["se"][i]
                s,ed=r["values"][d][k],a["ed"][k]
                data.append([a["n"],depth,"diagnostic" if d else "primary",name,x,se,s,ed,
                             x-s,s-ed,x-ed,(x-s)/se if se>1.e-9 else None,pop["bias"][i],
                             a["mc"]["first"]["value"][i],a["mc"]["second"]["value"][i],
                             verdict["critical"]*se+1.e-8,int(verdict["passed"]),
                             "|".join(verdict["failures"]),*[
                                 "/".join(map(str,z)) for z in
                                 (r["dims"],r["ranks"][d],r["spans"][d])]])
    assert len(data)==91
    buf=io.StringIO(newline="")
    csv.writer(buf,lineterminator="\n").writerows(data)
    return buf.getvalue().encode("utf-8-sig")


def release():
    root=SCRATCH/"benchmark2"
    stamp=HERE/"benchmark2.json"
    assert not root.exists() and not stamp.exists()
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    names=["plan.json","plan.md","reviews/numerical.md","reviews/technical.md","reviews/"+TAG+".md",
           "reviews/"+TAG+".json","records/ib1.json","records/"+TAG+".json",
           "proofs/"+TAG+".json","proofs/penalty_"+TAG+".json"]
    files={name:pin(name) for name in names}
    extra=files["proofs/penalty_"+TAG+".json"]
    meta=json.loads(extra)
    assert meta["stage"]==TAG and meta["verified"] is True and meta["reader"].isdigit()
    assert digest(extra).encode() in files["reviews/"+TAG+".md"]
    required=[PREFIX+k for k in ("proof.py","penalty.py","proofs/"+TAG+".json")]
    assert meta["sources"]=={k:digest(pin(k[len(PREFIX):])) for k in required}
    sources={k:digest(pin(k)) for k in ("publish.py","verify_table.py","penalty.py")}
    raw=verify(TAG,publish=True)
    assert set(raw)=={"ibverify"}|{"ib"+k+str(n) for n in range(4,9) for k in "str"}
    files.update({"raw/"+k+".json":s.encode("ascii") for k,s in raw.items()})
    table=files["comparison.csv"]=rows(raw)
    root.mkdir()
    dest=root/"Ising-MC-ED.zip"
    with zipfile.ZipFile(dest,"x") as archive:
        for k,v in sorted(files.items()):
            item=zipfile.ZipInfo(k)
            item.create_system=3
            item.external_attr=0o100600<<16
            item.compress_type=zipfile.ZIP_DEFLATED
            archive.writestr(item,v)
    with (root/"comparison.csv").open("xb") as fp:
        fp.write(table)
    receipt=dict(schema="ising-publication/2",sources=sources,archive=digest(dest.read_bytes()),
                 members={k:digest(v) for k,v in files.items()})
    with stamp.open("x",encoding="ascii",newline="\n") as fp:
        fp.write(json.dumps(receipt,sort_keys=True,indent=2)+"\n")
    print("PASS plaintext-awaiting-readback",receipt["archive"])


if __name__=="__main__":
    try:
        release()
    except BaseException as exc:
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno)
                                           for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
