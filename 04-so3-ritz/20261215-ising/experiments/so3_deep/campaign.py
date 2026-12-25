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
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RUNNER = ROOT / "experiments/so3_mc/n12"
sys.path.insert(0, str(RUNNER))
import dispatch as d
from bundle import git, encode, digest, require, link, WORK, NEW

BASE = "530e0501015da220fef767360a6c44584986b151"
PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x"
V1 = "experiments/so3_ritz_v1/"
PREFIX = "experiments/so3_deep/"
PACKAGE = "so3_ritz/src/so3_ritz/"
BLOCK = "so3_deep/"
SCRATCH = ROOT / "scratch/so3_deep"
d.HERE, d.SCRATCH, d.PARENT = HERE, SCRATCH, PARENT
NAME = r"[a-z][a-z0-9_]{0,30}"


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
                 PREFIX+"plan.md", BLOCK+"THEORY.md", PREFIX+"campaign.py", PREFIX+"bundle.py", PREFIX+"proof.py"):
        source(path)
    def distinct(pairs):
        mapping = dict(pairs)
        require(len(mapping) == len(pairs))
        return mapping

    source(V1+"lifecycle.py")
    # A released numerical anchor is recomputed without historical inputs.
    release = json.loads(source(V1+"spectrum3.json"),object_pairs_hook=distinct)
    require(release["ticket"]=="spectrum3")
    archive = ROOT/"scratch/so3_ritz_v1/spectrum3/so3-spectrum-1.0.0.zip"
    require(digest(archive.read_bytes())==release["archive"])
    with zipfile.ZipFile(archive) as z:
        stem = "so3-spectrum-1.0.0/"
        require(sorted(z.namelist())==sorted(stem+k for k in ["SHA256SUMS",*release["files"]]))
        meta = z.read(stem+"SHA256SUMS")
        require(digest(meta)==release["metadata"])
        require({s.split("  ")[1]:s.split("  ")[0] for s in meta.decode().splitlines()}==release["files"])
        for k,h in release["files"].items():
            path = k if k.startswith("so3_ritz/") else (V1+k if k=="dimensions.md" else "so3_dimensions/"+k)
            b = source(path)
            require(b==z.read(stem+k) and digest(b)==h)
    spec = json.loads(source(PREFIX+"plan.json"),object_pairs_hook=distinct)
    require(spec["schema"]=="so3-block-plan/2")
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
        require(entry["stage"] == gate and entry["cleared"] is True and
                entry["proof"] == pins[PREFIX+"proofs/"+gate+".json"] and
                re.fullmatch(r"[0-9a-f]{64}",entry["review_sha256"]) and
                digest(source(PREFIX+"reviews/"+gate+".md")) == entry["review_sha256"])

    primary = previous(settings["source"]) if "source" in settings else None
    for label, item in settings["jobs"].items():
        name = item["entry"]
        require(re.fullmatch(NAME, label) and re.fullmatch(NAME, name))
        audit = name=="block_audit"
        require(audit==(primary is not None))
        mode = "audit" if audit else item["cases"]["kind"]
        payload = {}
        for path in spec["modules"][mode]:
            require((path.startswith((PREFIX, BLOCK, PACKAGE, "so3_dimensions/")) or
                     path=="so3_ritz/validation/frontier.py") and path.endswith(".py"))
            if path.startswith(PACKAGE) or path.startswith(BLOCK) and "/validation/" not in path:
                target = path
            else:
                target = Path(path).name
            require(NEW+target not in payload)
            payload[NEW+target] = source(path)
        require(NEW+name+".py" in payload)
        if mode=="anchor":
            payload[NEW+"SHA256SUMS"] = meta
        payload[NEW+"cases.json"] = encode(item["cases"])
        inputs = {}
        if audit:
            require(set(item["inputs"])==set(primary["jobs"])==set(item["cases"]["inputs"]))
            require(len(item["inputs"])==len(primary["jobs"]))
            require(not set(primary["jobs"]).intersection(settings["jobs"]))
            inputs = {k:link(primary,k) for k in item["inputs"]}
        for b in payload.values():
            objects[digest(b)] = b
        require(0 < item["minutes"] <= 60 and 0 < item["mem_gib"] <= 6)
        jobs[label] = dict(entry=name, scope="review" if audit else "solver",
                           reference=False, files={p: digest(b) for p,b in payload.items()},
                           inputs=inputs, interface="multi" if audit else "none",
                           expect=["audit.json"] if audit else ["result.json"],
                           mem_gib=item["mem_gib"], minutes=item["minutes"], nodes=None)
    require(0 < len(jobs) <= 12)
    if primary:
        require(len(jobs)==1)
    else:
        require(all(not j["inputs"] for j in jobs.values()))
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
        require(d.run([sys.executable,"-I","-B",str(HERE/"proof.py"),"live",gate])
                == "VERIFIED "+gate)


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
