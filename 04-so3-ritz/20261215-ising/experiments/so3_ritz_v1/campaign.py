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
PARENT = "/nfs/work/researcher/dqcp_so3_ritz_v1_20261214.so00medz"
PREFIX = "experiments/so3_ritz_v1/"
PACKAGE = "so3_ritz/src/so3_ritz/"
VALIDATION = "so3_ritz/validation/"
SCRATCH = ROOT / "scratch/so3_ritz_v1"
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
                 PREFIX+"plan.md", PREFIX+"dimensions.md", PREFIX+"campaign.py", PREFIX+"bundle.py", PREFIX+"proof.py"):
        source(path)
    def distinct(pairs):
        mapping = dict(pairs)
        require(len(mapping) == len(pairs))
        return mapping

    # Every numerical stage must match both tested distributions byte-for-byte.
    source(PREFIX+"lifecycle.py")
    release = json.loads(source(PREFIX+"build3.json"),object_pairs_hook=distinct)
    wheel = json.loads(source(PREFIX+"wheel2.json"),object_pairs_hook=distinct)
    tree = "c68e24f4acc7281cccef165f5e5752ce391c7b49"
    require(git("rev-parse",commit+":so3_ritz").decode().strip()==release["tree"]==tree)
    require(release["ticket"]=="build3" and wheel["ticket"]=="wheel2")
    require(release["version"]==wheel["version"]=="1.0.0")
    archive = SCRATCH/"build3"/"so3-ritz-1.0.0.zip"
    distribution = SCRATCH/"wheel2"/"dist"/"so3_ritz-1.0.0-py3-none-any.whl"
    require(digest(archive.read_bytes())==release["archive"]==wheel["source"])
    require(digest(distribution.read_bytes())==wheel["wheel"])
    with zipfile.ZipFile(archive) as z, zipfile.ZipFile(distribution) as wh:
        require(sorted(z.namelist()) == sorted("so3-ritz-1.0.0/"+p for p in release["files"]))
        require(sorted(k for k in wh.namelist() if k.endswith(".py")) == sorted(wheel["files"]))
        for name,h in release["files"].items():
            raw = source("so3_ritz/"+name)
            require(h == digest(raw) and raw == z.read("so3-ritz-1.0.0/"+name))
            if name.startswith("src/"):
                require(h==wheel["files"][name[4:]] and raw==wh.read(name[4:]))
    spec = json.loads(source(PREFIX+"plan.json"), object_pairs_hook=distinct)
    require(spec["schema"]=="so3-ritz-plan/1")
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
        audit = name == "audit_v1"
        require(audit == (primary is not None))
        payload = {}
        for path in spec["modules"][name]:
            if name == "validate_v1" and path.startswith(VALIDATION):
                module = {"analytic":"scalar", "frontier":"frontier", "shell":"shell"}[item["cases"]["method"]]
                if path != VALIDATION+module+".py":
                    continue
            require(path.startswith((PREFIX, PACKAGE, VALIDATION)) and path.endswith(".py"))
            target = ("so3_ritz/" if path.startswith(PACKAGE) else "") + Path(path).name
            require(NEW+target not in payload)
            payload[NEW+target] = source(path)
        require(NEW+name+".py" in payload)
        payload[NEW+"cases.json"] = encode(item["cases"])
        inputs = {}
        if audit:
            require(set(item["inputs"]) == set(primary["jobs"]) == set(item["cases"]["inputs"]))
            require(len(item["inputs"]) == len(primary["jobs"]))
            require(not set(primary["jobs"]).intersection(settings["jobs"]))
            require(item["legacy"] == item["cases"]["legacy"])
            inputs = {k: link(primary, k) for k in item["inputs"]}
            for n in item.get("legacy", []):
                require(n in (3, 4, 12))
                size = "large" if n == 12 else "small"
                anchor = "first_"+size+"1"
                prefix = NEW+"first/"
                old = json.loads(source(prefix+"records/"+anchor+".json"))
                proof = json.loads(source(prefix+"proofs/"+size+".json"))
                key = "first"+str(n)
                require(proof["verified"] is True and proof["records"][anchor] ==
                        pins[prefix+"records/"+anchor+".json"])
                require(proof["pairs"][key]["source"]["receipt"] == old["jobs"][key]["receipt"])
                require(key not in inputs and key not in names)
                inputs[key] = link(old, key)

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
