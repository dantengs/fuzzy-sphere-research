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
PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/filtered.wchVOUxy"
V1 = "experiments/so3_ritz_v1/"
PREFIX = "experiments/so3_deep/filtered/"
CONTROL = "experiments/so3_deep/control/"
VALIDATE = "so3_deep/validation/"
SCRATCH = ROOT / "scratch/so3_filtered"
d.HERE, d.SCRATCH, d.PARENT = HERE, SCRATCH, PARENT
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
                 CONTROL+"plan.md", PREFIX+"check_order.py",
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

    if settings.get("gate"):
        gate = settings["gate"]
        data = json.loads(source(PREFIX+"proofs/"+gate+".json"))
        require(data["verified"] is True and data["stage"] == gate)
        for dep in (gate, spec["stages"][gate]["source"]):
            previous(dep)
            require(data["records"][dep] == pins[PREFIX+"records/"+dep+".json"])
        require(data["sources"] == fixed)
        entry = json.loads(source(PREFIX+"reviews/"+gate+".json"))
        path = PREFIX+"proofs/ordered_"+gate+".json"
        validate_order(json.loads(source(path)),gate,spec,pins[PREFIX+"proofs/"+gate+".json"],
                       pins[PREFIX+"check_order.py"])
        require(entry["ordered"]==pins[path])
        require(entry["stage"] == gate and entry["cleared"] is True and
                entry["proof"] == pins[PREFIX+"proofs/"+gate+".json"] and
                re.fullmatch(r"[0-9a-f]{64}",entry["review_sha256"]) and
                digest(source(PREFIX+"reviews/"+gate+".md")) == entry["review_sha256"])

    primary = previous(settings["source"]) if "source" in settings else None
    for label, item in settings["jobs"].items():
        name = item["entry"]
        require(re.fullmatch(NAME, label) and re.fullmatch(NAME, name))
        audit = name=="control_audit"
        require(audit==(primary is not None))
        mode = "audit" if audit else item["cases"]["kind"]
        payload = {}
        for path in spec["modules"][mode]:
            require((path.startswith((PREFIX,VALIDATE)) or path in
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
        require(0 < item["minutes"] <= 60 and 0 < item["mem_gib"] <= 12)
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
    """Re-authenticate all prior records before enlarging the problem."""
    plan = json.loads((HERE/"plan.json").read_bytes())
    setting = plan["stages"][stage]
    gate = setting.get("gate")
    if gate:
        require((HERE/"proofs"/(gate+".json")).is_file())
        require(d.run([sys.executable,"-I","-B",str(HERE/"check_order.py"),gate])
                == "ORDER REPLAY VERIFIED "+gate)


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
