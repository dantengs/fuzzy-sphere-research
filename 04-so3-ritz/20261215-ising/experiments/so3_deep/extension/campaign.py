"""Prepare *only* whitelisted sources for the new deterministic calculation.

The historical job runner is reused for encryption, SSH and Slurm only. The
installed numerical package has no such dependency. Inputs containing numerical
observations are only available to the comparison worker after both sides seal.
"""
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
PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/extension.3jCyMJTj"
V1 = "experiments/so3_ritz_v1/"
PREFIX = "experiments/so3_deep/extension/"
FILTER = "experiments/so3_deep/filtered/"
CONTROL = "experiments/so3_deep/control/"
VALIDATE = "so3_deep/validation/"
SCRATCH = ROOT / "scratch/so3_extension"
d.HERE, d.SCRATCH, d.PARENT = HERE, SCRATCH, PARENT
sys.path.insert(0,str(HERE))
from large import check_tar, collect
d.check_tar,d.collect=check_tar,collect
NAME = r"[a-z][a-z0-9_]{0,30}"


def validate_order(record,tag,spec,proof_hash,code_hash):
    sizes = next(iter(spec["stages"][tag]["jobs"].values()))["cases"]["sizes"]
    require(record==dict(stage=tag,ordered_replay=True,sizes=sizes,sources={
        PREFIX+"proofs/"+tag+".json":proof_hash, PREFIX+"check_order.py":code_hash}))


def snapshot(stage, commit):
    require(re.fullmatch(NAME, stage))
    git("merge-base", "--is-ancestor", BASE, commit)
    pins = {}

    def source(path):
        require(re.fullmatch(r"[a-zA-Z0-9_/.-]+", path) and ".." not in path)
        data = git("cat-file", "blob", commit + ":" + path)
        require(data == (ROOT / path).read_bytes())
        if path.startswith(WORK):
            require(data == git("cat-file", "blob", BASE + ":" + path))
        pins[path] = digest(data)
        return data

    supervisor = {p: source(p) for p in (WORK+"blind.py", NEW+"engine.py", NEW+"batch.sh")}
    for path in (NEW+"bundle.py", NEW+"dispatch.py", WORK+"scale/run.py",
                 CONTROL+"plan.md", FILTER+"plan.md", PREFIX+"large.py", PREFIX+"prior.py", PREFIX+"check_order.py",
                 PREFIX+"plan.md", PREFIX+"campaign.py", PREFIX+"bundle.py", PREFIX+"proof.py"):
        source(path)
    def distinct(pairs):
        mapping = dict(pairs)
        require(len(mapping) == len(pairs))
        return mapping

    source(V1+"lifecycle.py")
    spec = json.loads(source(PREFIX+"plan.json"),object_pairs_hook=distinct)
    require(spec["schema"]=="so3-control-plan/1")
    require(re.fullmatch(r"epyc[0-9a-z]+-[0-9]+-[0-9]+",spec["trial_node"]))
    names = [k for group in spec["stages"].values() for k in group["jobs"]]
    require(len(names) == len(set(names)))
    settings = spec["stages"][stage]
    jobs, objects = {}, {}
    # Lock the validation methods at the same time as the main method.
    for files in spec["modules"].values():
        for name in files:
            source(name)
    # Exactly the frozen modules from the small-shell tests. Progression
    # depends on their approved execution, never on their physical status.
    require(spec["modules"]==json.loads(source(FILTER+"plan.json"))["modules"])
    dependency=FILTER+"proofs/fl_check1.json"
    last=json.loads(source(dependency))
    for names in spec["modules"].values():
        require(all(last["sources"][key]==pins[key] for key in names))
    require(last["verified"] is True and last["stage"]=="fl_check1")
    gate=json.loads(source(FILTER+"reviews/fl_check1.json"))
    require(gate["cleared"] is True and gate["stage"]=="fl_check1")
    require(gate["proof"]==pins[dependency])
    require(gate["review_sha256"]==digest(source(FILTER+"reviews/fl_check1.md")))
    require(gate["ordered"]==digest(source(FILTER+"proofs/ordered_fl_check1.json")))
    for name in ("check_order.py","proof.py"):
        require(last["sources"][FILTER+name]==digest(source(FILTER+name)))
    fixed = pins.copy()

    def previous(step):
        record = json.loads(source(PREFIX+"records/"+step+".json"))
        require(record["stage"] == step and record["directory"] == PARENT+"/"+step)
        folder = SCRATCH / step
        b = (folder / "manifest.json").read_bytes()
        require(digest(b) == record["manifest"])
        info = json.loads(b)
        require(info["commit"] == record["commit"] and info["stage"] == step)
        require(all(info["git"][p] == h for p, h in fixed.items()))
        require(digest((folder / "input.tar").read_bytes()) == record["source_tar"])
        d.check_tar(folder / "sealed.tar", record, info)
        return record

    primary = previous(settings["source"]) if "source" in settings else None
    for label, item in settings["jobs"].items():
        name = item["entry"]
        require(re.fullmatch(NAME, label) and re.fullmatch(NAME, name))
        audit = name=="control_audit"
        require(audit==(primary is not None))
        mode = "audit" if audit else item["cases"]["kind"]
        payload = {}
        for path in spec["modules"][mode]:
            require((path.startswith((FILTER,VALIDATE)) or path in
                     (CONTROL+"control_worker.py",CONTROL+"control_audit.py")) and path.endswith(".py"))
            target = Path(path).name
            require(NEW+target not in payload)
            payload[NEW+target] = source(path)
        require(NEW+name+".py" in payload)
        payload[NEW+"cases.json"] = encode(item["cases"])
        inputs = {}
        if audit:
            require(set(item["inputs"])==set(primary["jobs"])==set(item["cases"]["inputs"]))
            require(len(item["inputs"])==len(primary["jobs"]))
            require(not set(primary["jobs"]).intersection(settings["jobs"]))
            inputs = {k:link(primary,k) for k in item["inputs"]}
        for b in payload.values():
            objects[digest(b)] = b
        require(0 < item["minutes"] <= 360 and 0 < item["mem_gib"] <= 52)
        jobs[label] = dict(entry=name, scope="control_review" if audit else "control",
                           reference=mode!="trial", files={p: digest(b) for p,b in payload.items()},
                           inputs=inputs, interface="multi" if audit else "none",
                           expect=["audit.json"] if audit else ["result.json","states.npz"],
                           mem_gib=item["mem_gib"], minutes=item["minutes"],
                           nodes=spec["trial_node"] if mode!="reference" else None)
    require(0 < len(jobs) <= 12)
    if primary:
        require(len(jobs)==1)
        one = next(iter(settings["jobs"].values()))
        require(one["cases"]["inputs"]=={
            k:v["cases"] for k,v in spec["stages"][settings["source"]]["jobs"].items()})
    else:
        for key,job in jobs.items():
            require(not job["inputs"])
            if not job["reference"]:
                require(set(job["files"])=={NEW+f for f in
                    ("control_worker.py","neutral.py","filters.py","ladder.py","cases.json")})

    doc = encode(dict(format="so3-cluster/1", stage=stage, commit=commit, base=BASE,
                      jobs=jobs, supervisor={p:digest(b) for p,b in supervisor.items()}, git=pins))
    data = {"manifest.json": doc, **supervisor, **{"objects/"+h:b for h,b in objects.items()}}
    return data, fixed


def check_gate(stage):
    require(stage in d.read(HERE/"plan.json")["stages"])
    require(d.run([sys.executable,"-I","-B",str(HERE/"prior.py")])
            =="ORDER REPLAY VERIFIED fl_check1")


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
