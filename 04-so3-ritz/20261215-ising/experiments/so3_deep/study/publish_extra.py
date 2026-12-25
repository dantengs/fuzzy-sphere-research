"""Recover two separately approved experiments. Keep only a compressed raw JSON copy."""
from pathlib import Path
import json
import re
import subprocess
import sys
import traceback
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
ROOT=BASE.parents[1]
sys.path[:0]=[str(HERE),str(BASE)]
from artifacts import canonical, digest, need, pretty, source_hashes
import summary_tables


def git(*args):
    return subprocess.run(["git","--no-replace-objects",*args],cwd=ROOT,check=True,
                          capture_output=True).stdout


def pack(family,ticket,raw,views,groups,hashes):
    title={"boundary":"Boundary-results.zip","paired":"Paired-results.zip"}[family]
    dest=ROOT/"scratch"/("so3_"+family)/ticket
    stamp=BASE/family/(ticket+".json")
    need(not dest.exists() and not stamp.exists())
    files={**views,**raw}
    need(len(files)==len(raw)+len(views) and "sources.json" not in files)
    need(all(re.fullmatch("[a-zA-Z0-9_./-]+",k) and not k.startswith("/") and ".." not in k
             for k in files))
    index=dict(schema="so3-summary-tables/1",family=family,groups=groups,sources=hashes,
               files={k:digest(v) for k,v in files.items()})
    files["sources.json"]=pretty(index)
    dest.mkdir(exist_ok=False)
    for name,data in views.items():
        with (dest/name).open("xb") as f:
            f.write(data)
    target=dest/title
    with zipfile.ZipFile(target,"x") as a:
        for k in sorted(files):
            member=zipfile.ZipInfo(k)
            member.create_system=3
            member.external_attr=0o100600<<16
            member.compress_type=zipfile.ZIP_DEFLATED
            a.writestr(member,files[k])
    with zipfile.ZipFile(target) as a:
        need(a.testzip() is None and sorted(files)==a.namelist())
        need(all(a.read(k)==v for k,v in files.items()))
        need(all(a.read(k)==(dest/k).read_bytes() for k in views))
    tag=digest(target.read_bytes())
    with stamp.open("xb") as f:
        f.write(pretty(dict(schema="so3-summary-receipt/1",ticket=ticket,study=family,
                            archive=title,sha256=tag,sources=digest(files["sources.json"]),
                            count=len(files))))
    print("SEALED",ticket,tag)


def release(family,ticket):
    need(family in ("boundary","paired") and re.fullmatch(family+"[1-9][0-9]*",ticket))
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    home=BASE/family
    sys.path.insert(0,str(home))
    from proof import verify
    need(Path(sys.modules["proof"].__file__).resolve()==home/"proof.py")
    plan=json.loads((home/"plan.json").read_bytes())["stages"]
    tags=[k for k,v in plan.items() if "source" in v]
    need(len(tags)==4 and len(plan)==8)
    paths=[Path(__file__).resolve(),HERE/"summary_tables.py",BASE/"artifacts.py"]
    if family=="boundary":
        from nested_gate import gate
        need(tags==gate("publish"))
        paths+= [home/"check_nested.py",home/"nested_gate.py"]
    else:
        paths+= [home/"runtime_probe.py",home/"reviews/technical3.md"]
    files={}
    for path in ("plan.json","plan.md","design.md"):
        paths.append(home/path)
        files[path]=(home/path).read_bytes()
    for tag in tags:
        rels=["records/"+k+".json" for k in (tag,plan[tag]["source"])]
        rels.extend(("reviews/"+tag+".md","reviews/"+tag+".json","proofs/"+tag+".json"))
        if family=="boundary":
            rels.append("proofs/nested_"+tag+".json")
        else:
            rels.append("proofs/runtime_"+tag+".json")
        for rel in rels:
            paths.append(home/rel)
            files["evidence/"+rel]=(home/rel).read_bytes()
        proof=json.loads(files["evidence/proofs/"+tag+".json"])
        paths+= [ROOT/p for p in proof["sources"]]
        if family=="paired":
            blob=files["evidence/proofs/runtime_"+tag+".json"]
            meta=json.loads(blob)
            need(meta["stage"]==tag and meta["script"]==digest((home/"runtime_probe.py").read_bytes()))
            need(meta["proof"]==digest(files["evidence/proofs/"+tag+".json"]))
            need(digest(blob).encode("ascii") in files["evidence/reviews/"+tag+".md"])
            need(meta["producer_bits"]==64 and meta["threads"]==1 and meta["architecture"]=="Haswell")
            need(set(meta["jobs"])==set(proof["jobs"]))
            for name,j in meta["jobs"].items():
                need(j["runtime"]==proof["jobs"][name]["runtime"] and j["kernels"])
    hashes=source_hashes(ROOT,git,sorted(set(paths)))
    # A second verification of each other wave occurs inside verify. Its live
    # reader accepts only the hashes committed to the sealed review evidence.
    groups=[]
    studies=[]
    for tag,ns in zip(tags,([3,4],[5,6],[7,8],[9,10,11,12])):
        raw=verify(tag,publish=True)
        proof=json.loads(files["evidence/proofs/"+tag+".json"])
        key,=plan[tag]["jobs"]
        need(set(raw)==set(proof["jobs"]))
        for label,data in raw.items():
            path="raw/"+label+".json"
            need(path not in files and digest(data.encode("ascii"))==proof["jobs"][label]["sha256"])
            files[path]=data.encode("ascii")
        audit=json.loads(raw[key])
        members=audit["assessments"]
        need(audit["verified"] is True and audit["sizes"]==ns==[r["n"] for r in members])
        need(audit["calibration"]==proof["calibration"]==digest(canonical(members)))
        need(audit["inputs"]=={k:digest(v.encode("ascii")) for k,v in raw.items() if k!=key})
        groups.append(dict(stage=tag,sizes=ns,raw=key,calibration=audit["calibration"]))
        if family=="paired":
            data={k:json.loads(v) for k,v in raw.items() if k!=key}
            need(audit["measurements"]=={k:r["measurements"] for k,r in data.items()})
            rows=[r for producer in data.values() for r in producer["rows"]]
            need(sorted(r["n"] for r in rows)==ns)
            for evidence in members:
                doc,=[r for r in rows if r["n"]==evidence["n"]]
                need(evidence["report_sha256"]==digest(canonical(doc)))
                studies.append((evidence,doc))
        else:
            studies.extend(members)
    views=getattr(summary_tables,family)(studies)
    need(hashes==source_hashes(ROOT,git,sorted(set(paths))))
    pack(family,ticket,files,views,groups,hashes)


if __name__=="__main__":
    try:
        release(*sys.argv[1:])
    except BaseException as exc:
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno)
                                           for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
