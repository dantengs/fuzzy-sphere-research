"""Build independent per-job allowlists from committed blobs, with no repository export."""
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile

HERE = Path(__file__).resolve().parent
MC = HERE.parent
ROOT = MC.parents[1]
sys.path.insert(0, str(MC/"scale"))
import run as n5
from blind import WORK, LIB, digest, encode, require

BASE = "4ecd75fc97592c94f51c72a01a4dc4b38d458bff"
NEW = WORK+"n12/"
NAME = r"[a-z][a-z0-9_]{0,30}"


def git(*args):
    return subprocess.check_output(["git", "--no-replace-objects", "-C", str(ROOT), *args])


def build(step):
    require(git("branch", "--show-current").strip() == b"codex/fuzzy-sphere-so3-mc")
    require(re.fullmatch(NAME, step))
    commit = git("rev-parse", "HEAD").decode().strip()
    originals = {}

    def source(path):
        require(re.fullmatch(r"[a-zA-Z0-9_/.-]+", path) and ".." not in path)
        data = git("cat-file", "blob", commit+":"+path)
        require(data == (ROOT/path).read_bytes())
        if not path.startswith(NEW):
            require(data == git("cat-file", "blob", BASE+":"+path))
        originals[path] = digest(data)
        return data

    cfg = json.loads(source(NEW+"stages/"+step+".json"))
    require(cfg["stage"] == step)
    core = {p: source(p) for p in (WORK+"blind.py", NEW+"engine.py", NEW+"batch.sh")}
    for name in ("bundle.py", "dispatch.py"):
        source(NEW+name)
    for name in ("run.py", "round.json", "protocol.md", "native.py", "mc_job.py"):
        source(WORK+"scale/"+name)
    prod = {WORK+p: source(WORK+p) for p in ("fields.py", "states.py", "sample.py",
                                              "walk.py", "analyse.py", "plan.md", "reference.py")}
    lib = {LIB+p: source(LIB+p) for p in ("model.py", "propagator.py", "ed.py", "operators.py")}
    original = json.loads((MC/"scale"/"round.json").read_bytes())
    jobs, objects = {}, {}
    for group in cfg["groups"]:
        scope, entry = group["scope"], group["entry"]
        require(scope in ("prior", "control", "solver", "review", "control_review", "report"))
        require(re.fullmatch(NAME, entry))
        require(0 < group["minutes"] <= 720 and 1 <= group["mem_gib"] <= 16)
        for label in group["labels"]:
            require(re.fullmatch(NAME, label) and label not in jobs)
            if scope == "prior":
                files = n5.snapshot(label, original)
                base = json.loads(source(WORK+"scale/n5-20261213.json"))
                inputs = {label: link(base, label)}
                require(inputs[label]["freeze"] == base["jobs"][label]["freeze"])
            else:
                files = {LIB+"__init__.py": b"", LIB+"native.py": source(WORK+"scale/native.py")}
                for rel in group.get("core", []):
                    key = (LIB if rel in ("model.py", "propagator.py", "ed.py", "operators.py") else WORK)+rel
                    data = (lib if key.startswith(LIB) else prod)[key]
                    files[key] = n5.compat(data) if rel == "states.py" else data
                if "plan" in group:
                    files[WORK+"plan.json"] = source(NEW+group["plan"])
                inputs = {}
                for item in group.get("from", []):
                    require(scope in ("review", "control_review", "report") and re.fullmatch(NAME, item["stage"]))
                    if scope == "control_review":
                        require(item["stage"].startswith("controls") and item["labels"] == ["$"])
                    base = json.loads(source(NEW+"records/"+item["stage"]+".json"))
                    require(base["stage"] == item["stage"])
                    for key in item["labels"]:
                        key = label if key == "$" else key
                        alias = item.get("prefix", "")+key
                        require(alias not in inputs and re.fullmatch(NAME, alias))
                        inputs[alias] = link(base, key)
            for item in group["files"]:
                require(re.fullmatch(r"[a-zA-Z0-9_-]+\.(py|json|md)", item))
                files[NEW+item] = source(NEW+item)
            require(NEW+entry+".py" in files)
            reference = scope in ("control", "control_review") or (scope == "prior" and label == "ed")
            if not reference:
                require(not any(Path(f).name in ("ed.py", "reference.py", "operators.py") for f in files))
            if scope in ("solver", "control"):
                require(not inputs and not group.get("from"))
            require(scope != "solver" or not group.get("input"))
            for data in files.values():
                objects[digest(data)] = data
            jobs[label] = dict(entry=entry, scope=scope, reference=reference,
                               files={p: digest(b) for p, b in files.items()},
                               inputs=inputs, interface=group.get("input", "none"),
                               expect=group["expect"], mem_gib=group["mem_gib"],
                               minutes=group["minutes"], nodes=group.get("nodes"))
    require(0 < len(jobs) <= 24)
    doc = encode(dict(format="so3-cluster/1", stage=step, commit=commit, base=BASE, jobs=jobs,
                      supervisor={p: digest(b) for p, b in core.items()}, git=originals))
    target = ROOT/"scratch"/"so3_n12"/step
    target.mkdir(parents=True, exist_ok=False)
    path = target/"input.tar"
    payload = {"manifest.json": doc, **core, **{"objects/"+k: v for k, v in objects.items()}}
    with tarfile.open(path, "x") as archive:
        for key in sorted(payload):
            item = tarfile.TarInfo(key)
            data = payload[key]
            item.mode, item.size = 0o600, len(data)
            archive.addfile(item, io.BytesIO(data))
    (target/"manifest.json").write_bytes(doc)
    print(json.dumps(dict(commit=commit, stage=step, manifest=digest(doc),
                          source_tar=digest(path.read_bytes()), jobs=list(jobs))))


def link(record, key):
    spec = record["jobs"][key]
    require(spec["state"] == "COMPLETED" and spec["exit_code"] == "0:0")
    return dict(root=record["directory"], label=key, receipt=spec["receipt"],
                slurm=str(spec["id"]), node=spec["node"],
                freeze=spec["freeze"], manifest=record["manifest"], commit=record["commit"])


if __name__ == "__main__":
    build(sys.argv[1])
