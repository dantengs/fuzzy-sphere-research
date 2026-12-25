"""Stage only the authorized trial vectors. No reference job is linked."""
import io
import json
from pathlib import Path
import re
import sys
import tarfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RUNNER = ROOT / "experiments/so3_mc/n12"
sys.path.insert(0, str(RUNNER))
import dispatch as d
from bundle import git, encode, digest, require, link, WORK, NEW

BASE = "530e0501015da220fef767360a6c44584986b151"
PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/dipole.Z7w1ZOnI"
V1 = "experiments/so3_ritz_v1/"
FILTER = "experiments/so3_deep/filtered/"
PREFIX = "experiments/so3_deep/tower/"
CONTROL = "experiments/so3_deep/control/"
VALIDATE = "so3_deep/validation/"
SCRATCH = ROOT / "scratch/so3_tower"
d.HERE, d.SCRATCH, d.PARENT = HERE, SCRATCH, PARENT
NAME = r"[a-z][a-z0-9_]{0,30}"


UPSTREAM = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/filtered.wchVOUxy"
GROUPS = {"fs_check3":("fs3",["fst3","fst4"]),"fm_check1":("fm1",["fmt5","fmt6"]),
          "fl_check1":("fl1",["flt7"])}


def snapshot(stage,commit):
    require(re.fullmatch(NAME,stage))
    git("merge-base","--is-ancestor",BASE,commit)
    pins = {}

    def grab(path):
        require(re.fullmatch("[a-zA-Z0-9_/.-]+",path) and ".." not in path)
        raw = git("cat-file","blob",commit+":"+path)
        require((ROOT/path).read_bytes()==raw)
        if path.startswith(WORK):
            require(raw==git("cat-file","blob",BASE+":"+path))
        pins[path]=digest(raw)
        return raw

    supervisors = {p:grab(p) for p in (WORK+"blind.py",NEW+"engine.py",NEW+"batch.sh")}
    for p in (NEW+"bundle.py",NEW+"dispatch.py",WORK+"scale/run.py",V1+"lifecycle.py",
              FILTER+"plan.md",FILTER+"plan.json",FILTER+"check_order.py",FILTER+"proof.py",
              PREFIX+"moments.py",PREFIX+"campaign.py",PREFIX+"bundle.py",PREFIX+"plan.md",PREFIX+"proof.py"):
        grab(p)
    py = {NEW+Path(k).name:grab(k) for k in
          (PREFIX+"dipole.py",VALIDATE+"neutral.py",VALIDATE+"independent.py")}
    spec = json.loads(grab(PREFIX+"plan.json"))
    require(spec["schema"]=="tower-jobs/1" and list(x["source"] for x in spec["stages"].values())==list(GROUPS))
    fixed = pins.copy()
    job=spec["stages"][stage]
    tag=job["source"]
    primary,names=GROUPS[tag]
    label=job["label"]
    require(re.fullmatch(NAME,label) and label==stage+"probe")

    def approved(prefix,step):
        source=prefix+"proofs/"+step+".json"
        data=json.loads(grab(source))
        path=prefix+"reviews/"+step
        note=grab(path+".md")
        gate=json.loads(grab(path+".json"))
        require(data["stage"]==step==gate["stage"] and gate["cleared"] is True and data["verified"] is True)
        require(gate["review_sha256"]==digest(note) and gate["proof"]==pins[source])
        if prefix==FILTER:
            order=grab(prefix+"proofs/ordered_"+step+".json")
            require(digest(order)==gate["ordered"] and json.loads(order)["ordered_replay"] is True)
        return data

    upstream=approved(FILTER,tag)
    for name in ("neutral.py","independent.py"):
        require(upstream["sources"][VALIDATE+name]==fixed[VALIDATE+name])
    p=FILTER+"records/"+primary+".json"
    record=json.loads(grab(p))
    require(record["stage"]==primary and pins[p]==upstream["records"][primary])
    require(record["directory"]==UPSTREAM+"/"+primary)
    source=ROOT/"scratch/so3_filtered"/primary
    b=(source/"manifest.json").read_bytes()
    require(digest(b)==record["manifest"])
    upstream_doc=json.loads(b)
    require(upstream_doc["commit"]==record["commit"] and upstream_doc["stage"]==primary)
    d.check_tar(source/"sealed.tar",record,upstream_doc)
    cases,links={},{}
    for k in names:
        entry=upstream_doc["jobs"][k]
        require(entry["entry"]=="control_worker" and entry["reference"] is False and not entry["inputs"])
        require(upstream["jobs"][k]["receipt"]==record["jobs"][k]["receipt"])
        links[k]=link(record,k)
        cases[k]=dict(n=int(k[-1]),sha256=upstream["jobs"][k]["sha256"])
    steps=list(spec["stages"])
    i=steps.index(stage)
    if i:
        gate=steps[i-1]
        previous=approved(PREFIX,gate)
        r=PREFIX+"records/"+gate+".json"
        prior=json.loads(grab(r))
        require(prior["stage"]==gate and pins[r]==previous["record"] and previous["fixed"]==fixed)
    py[NEW+"cases.json"]=encode(dict(job=label,sources=cases))
    mem=job["mem_gib"]
    require(1<=mem<=10)
    task=dict(entry="dipole",scope="control_review",reference=True,interface="multi",
              files={k:digest(v) for k,v in py.items()},inputs=links,
              expect=["audit.json"],mem_gib=mem,minutes=15,nodes=None)
    doc=encode(dict(format="so3-cluster/1",stage=stage,commit=commit,base=BASE,
                    jobs={label:task},supervisor={k:digest(v) for k,v in supervisors.items()},git=pins))
    return {"manifest.json":doc,**supervisors,**{"objects/"+digest(v):v for v in py.values()}},fixed


def check_gate(stage):
    spec=d.read(HERE/"plan.json")["stages"]
    step=spec[stage]["source"]
    require(d.run([sys.executable,"-I","-B",str(ROOT/FILTER/"check_order.py"),step])
            =="ORDER REPLAY VERIFIED "+step)
    i=list(spec).index(stage)
    if i:
        prior=list(spec)[i-1]
        require(d.run([sys.executable,"-I","-B",str(HERE/"proof.py"),"live",prior])
                =="VERIFIED "+prior)


def build(stage):
    require(git("branch", "--show-current").strip() == b"codex/fuzzy-sphere-so3-mc")
    commit = git("rev-parse", "HEAD").decode().strip()
    data, _ = snapshot(stage, commit)
    check_gate(stage)
    folder = SCRATCH / stage
    folder.mkdir(parents=True, exist_ok=False)
    with tarfile.open(folder / "input.tar", "x") as archive:
        for name, raw in sorted(data.items()):
            item = tarfile.TarInfo(name)
            item.mode, item.size = 0o600, len(raw)
            archive.addfile(item, io.BytesIO(raw))
    doc = data["manifest.json"]
    (folder / "manifest.json").write_bytes(doc)
    print(json.dumps(dict(commit=commit, stage=stage, manifest=digest(doc),
                          source_tar=digest((folder / "input.tar").read_bytes()),
                          jobs=list(json.loads(doc)["jobs"]))))
