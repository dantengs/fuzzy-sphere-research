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
TAG="ic_check1"


def pin(name):
    data=(HERE/name).read_bytes()
    assert data==git("cat-file","blob","HEAD:"+PREFIX+name)
    return data


def rows(raw):
    trial=json.loads(raw["ics1"])["rows"]
    audit=json.loads(raw["icverify"])["assessments"]
    assert [a["n"] for a in audit]==[t["n"] for t in trial]==[4,5,6]
    data=[["N","depth","role","quantity","MC","SE","trial_sum","ED","MC_minus_sum",
           "sum_minus_ED","MC_minus_ED","MC_minus_sum_over_SE","JK_bias",
           "replica1","replica2","warnings"]]
    for t,a in zip(trial,audit):
        for y,r in zip(t["levels"],a["population"]):
            assert y["depth"]==r["depth"]
            pool=y["pool"]
            for i,name in enumerate(FIELDS):
                mc,err=pool["value"][i],pool["se"][i]
                full,ed=r["total"][i],a["ed"][i]
                notes=[]
                for batch in ("pool","first","second"):
                    tags=y[batch]["flags"]
                    if "LOW_DENOMINATOR" in tags and i>=7:
                        notes.append(batch+"_low_denominator")
                    for k in ("BIAS","FLOOR"):
                        if k+"_"+str(i) in tags:
                            notes.append(batch+"_"+k.lower())
                if i in y["discord"]:
                    notes.append("replica_disagreement")
                z=(mc-full)/err if err>1.e-9 else None
                data.append([a["n"],r["depth"],"primary" if r["depth"]==3 else "diagnostic",
                             name,mc,err,full,ed,mc-full,full-ed,mc-ed,z,pool["bias"][i],
                             y["first"]["value"][i],y["second"]["value"][i],"|".join(notes)])
    assert len(data)==55
    buf=io.StringIO(newline="")
    csv.writer(buf,lineterminator="\n").writerows(data)
    return buf.getvalue().encode("utf-8-sig")


def release():
    root=SCRATCH/"benchmark1"
    stamp=HERE/"benchmark1.json"
    assert not root.exists() and not stamp.exists()
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    names=["plan.json","plan.md","reviews/numerical.md","reviews/technical.md","reviews/"+TAG+".md",
           "reviews/"+TAG+".json","records/ic1.json","records/"+TAG+".json",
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
    assert set(raw)=={"ics1","icr1","icverify"}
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
    receipt=dict(schema="ising-publication/1",sources=sources,archive=digest(dest.read_bytes()),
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
