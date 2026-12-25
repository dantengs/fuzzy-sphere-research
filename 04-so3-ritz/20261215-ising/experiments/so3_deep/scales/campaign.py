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
PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/scales.AvaWc55L"
V1 = "experiments/so3_ritz_v1/"
PREFIX = "experiments/so3_deep/scales/"
BLOCK = "experiments/so3_deep/"
BLOCK_PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x"
SCRATCH = ROOT / "scratch/so3_scales"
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
                 PREFIX+"plan.md", PREFIX+"reconstruct.py", PREFIX+"campaign.py", PREFIX+"bundle.py", PREFIX+"proof.py"):
        source(path)
    def distinct(pairs):
        mapping = dict(pairs)
        require(len(mapping) == len(pairs))
        return mapping

    source(V1+"lifecycle.py")
    spec = json.loads(source(PREFIX+"plan.json"),object_pairs_hook=distinct)
    require(spec["schema"]=="so3-scales-plan/1")
    names = [k for group in spec["stages"].values() for k in group["jobs"]]
    require(len(names) == len(set(names)))
    settings = spec["stages"][stage]
    jobs, objects = {}, {}
    # Lock the validation methods at the same time as the main method.
    for files in spec["modules"].values():
        for name in files:
            source(name)
    build = source(BLOCK+"native1.json")
    native = json.loads(build)
    require(native["schema"]=="so3-native/1" and native["ticket"]=="native1")
    require(native["identical_builds"]==2 and native["remote"]==BLOCK_PARENT+"/native1")
    require(digest(source(BLOCK+"build_probes.py"))==native["builder"])
    git("merge-base","--is-ancestor",native["commit"],commit)
    for rel in ("residual/scalar_norm.cpp","scales/scale_norm.cpp"):
        require(digest(source(BLOCK+rel))==native["inputs"][rel])
        require(native["inputs"][rel]==digest(git("cat-file","blob",native["commit"]+":"+BLOCK+rel)))
    binary = "scale_norm.so"
    lib = (ROOT/"scratch/so3_deep/native1"/binary).read_bytes()
    require(lib.startswith(b"\x7fELF") and digest(lib)==native["images"][binary])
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
        for dep in (gate, spec["stages"][gate]["source"], spec["stages"][gate]["matrix_gate"]):
            previous(dep)
            require(data["records"][dep] == pins[PREFIX+"records/"+dep+".json"])
        require(data["sources"] == fixed)
        entry = json.loads(source(PREFIX+"reviews/"+gate+".json"))
        require(entry["stage"] == gate and entry["cleared"] is True and
                entry["proof"] == pins[PREFIX+"proofs/"+gate+".json"] and
                re.fullmatch(r"[0-9a-f]{64}",entry["review_sha256"]) and
                digest(source(PREFIX+"reviews/"+gate+".md")) == entry["review_sha256"])

    origin = settings.get("source",settings.get("matrix_source"))
    primary = previous(origin) if origin else None
    if "source" in settings:
        gate = settings["matrix_gate"]
        first = spec["stages"][gate]
        require(first["matrix_source"]==origin and not "source" in first)
        validation = previous(gate)
        require(len(validation["jobs"])==1)
        label0, = validation["jobs"]
        require(validation["jobs"][label0]["state"]=="COMPLETED" and
                validation["jobs"][label0]["exit_code"]=="0:0")
        gate_job, = first["jobs"].values()
        audit_job, = settings["jobs"].values()
        require(gate_job["cases"]==dict(audit_job["cases"],extra={}))
        require(gate_job["entry"]==audit_job["entry"]=="scale_audit")
    for label, item in settings["jobs"].items():
        name = item["entry"]
        require(re.fullmatch(NAME, label) and re.fullmatch(NAME, name))
        audit = name=="scale_audit"
        require(audit==(primary is not None))
        mode = "audit" if audit else item["cases"]["kind"]
        payload = {}
        for path in spec["modules"][mode]:
            require((path.startswith(PREFIX) or path in {"experiments/so3_deep/residual/scalar_norm.cpp",
                    "so3_deep/validation/neutral.py"}) and path.endswith((".py",".cpp")))
            target = Path(path).name
            require(NEW+target not in payload)
            payload[NEW+target] = source(path)
        require(NEW+name+".py" in payload)
        if mode=="stream":
            payload[NEW+binary] = lib
            payload[NEW+"native1.json"] = build
        payload[NEW+"cases.json"] = encode(item["cases"])
        inputs = {}
        if audit:
            require(set(item["inputs"])==set(primary["jobs"])==set(item["cases"]["inputs"]))
            require(len(item["inputs"])==len(primary["jobs"]))
            require(not set(primary["jobs"]).intersection(settings["jobs"]))
            inputs = {k:link(primary,k) for k in item["inputs"]}
            require(bool(item["cases"]["extra"])==("source" in settings))
            if "source" in settings:
                extras = item["cases"]["extra"]
                require(all(v.get("kind","pole") in ("pole","anchor") for v in extras.values()))
                for kind in ("pole","anchor"):
                    covered = [n for v in extras.values() if v.get("kind","pole")==kind
                               for n in v["sizes"] if n!=2]
                    require(sorted(covered)==item["cases"]["sizes"]==sorted(set(covered)))
            for k, old in item["cases"]["extra"].items():
                phase, stage0 = old["proof"], old["group"]
                require(set(old["sizes"])<=set(item["cases"]["sizes"])|({2} if stage0=="bs4" else set()))
                require(k not in inputs and k in {"bsp","bmp","blp9","blp11","blp12","bsa","bma","bla"})
                require((stage0,phase) in {("bs4","bs_check4"),("bm1","bm_check1"),("bl1","bl_check1")})
                key = BLOCK+"records/"+stage0+".json"
                record = json.loads(source(key))
                prior = json.loads(source(BLOCK+"proofs/"+phase+".json"))
                clearance = json.loads(source(BLOCK+"reviews/"+phase+".json"))
                require(prior["verified"] is True and prior["stage"]==phase)
                require(clearance["cleared"] is True and clearance["stage"]==phase)
                require(clearance["proof"]==pins[BLOCK+"proofs/"+phase+".json"])
                require(clearance["review_sha256"]==digest(source(BLOCK+"reviews/"+phase+".md")))
                require(record["stage"]==stage0 and record["directory"]==BLOCK_PARENT+"/"+stage0)
                require(prior["records"][stage0]==pins[key])
                require(prior["jobs"][k]["receipt"]==record["jobs"][k]["receipt"])
                inputs[k] = link(record,k)
        for b in payload.values():
            objects[digest(b)] = b
        require(0 < item["minutes"] <= 60 and 0 < item["mem_gib"] <= 12)
        jobs[label] = dict(entry=name, scope="scales_review" if audit else "scales",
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
    if "matrix_gate" in setting:
        step = setting["matrix_gate"]
        require(d.run([sys.executable,"-I","-B",str(HERE/"proof.py"),"matrix",step])
                == "VERIFIED "+step)
    gate = setting.get("gate")
    if gate:
        require((HERE/"proofs"/(gate+".json")).is_file())
        require(d.run([sys.executable,"-I","-B",str(HERE/"proof.py"),"live",gate])
                == "VERIFIED "+gate)


def build(stage):
    require(git("branch", "--show-current").strip() == b"codex/fuzzy-sphere-so3-mc")
    commit = git("rev-parse", "HEAD").decode().strip()
    check_gate(stage)
    data, _ = snapshot(stage, commit)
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
