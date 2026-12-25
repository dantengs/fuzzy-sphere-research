"""Small, content-pinned campaign releases for pilot and independent runs."""
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
import shutil
from tempfile import TemporaryDirectory

import numpy as np
import scipy

from . import analysis, archive, campaign, config, rng
from .compact import _publish

SOURCE = Path(__file__).resolve().parents[1]


def load(path):
    def unique(pairs):
        obj = dict(pairs)
        if len(pairs) != len(obj):
            raise ValueError("duplicate configuration key")
        return obj
    return json.loads(Path(path).read_bytes(), object_pairs_hook=unique)


def check_rules(rules):
    counts = dict(window=3, padding=1, pilot_chains=3, chains=3, warmup=1, block_length=1)
    tests = {"z", "min_snr", "max_relative_se"}
    if (not isinstance(rules, dict) or set(rules) - {"retain_full_grid"} != set(counts) | tests
            or type(rules.get("retain_full_grid",False)) is not bool
            or any(type(rules[k]) is not int or rules[k] < v for k,v in counts.items())
            or any(type(rules[k]) not in (float,int) or not math.isfinite(rules[k])
                   or rules[k] <= 0 for k in tests)):
        raise ValueError("invalid or incomplete blind rules")


def runtime():
    return dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                frontend={p.name:archive.digest(p) for p in sorted((SOURCE/"frontend").glob("*.py"))})


def publish(dest, writer, *protected):
    """Stage in a sibling and use the archive's no-replace publication path."""
    dest = Path(dest)
    if os.path.lexists(dest):
        raise FileExistsError(dest)
    dest = dest.resolve()
    if any(p in dest.parents for p in (SOURCE, *protected)):
        raise ValueError("use a new output separate from code and input directories")
    dest.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        work = Path(tmp)/"stage"
        work.mkdir()
        pin = writer(work)
        _publish(work, dest)
    return pin


def _inputs(spec,tables):
    """Bind the true PCG64 states and complete byte payload before submission."""
    states = set()
    if spec["stage"]=="production":
        for cfg in spec["pilot_configs"].values():
            for i in range(spec["rules"]["pilot_chains"]):
                states.add(rng.initial_state(cfg["root_seed"],cfg["task_id"],i).tobytes())
    inputs = {}
    for point in plan(spec)["points"]:
        label = Path(point["config"]).stem
        cfg = spec["configs"][label]
        arrays = config.tensors(cfg,tables)
        inputs[label] = []
        for i in point["chains"]:
            state = rng.initial_state(cfg["root_seed"],cfg["task_id"],i)
            if state.tobytes() in states:
                raise ValueError("repeated random stream across campaigns")
            states.add(state.tobytes())
            payload = config.encode(dict(cfg,chain_id=i),dict(arrays,rng_state=state))[0]
            inputs[label].append(sha256(payload).hexdigest())
    return inputs


def plan(spec):
    rules = spec["rules"]
    count = rules["pilot_chains" if spec["stage"]=="pilot" else "chains"]
    return dict(points=[dict(config=k+".json", chains=list(range(count)))
                        for k in sorted(spec["configs"])])


def freeze(parent, blas, out, spec):
    """Derive a minimal job release. Bind the policy and selection into the Slurm snapshot."""
    parent, blas = Path(parent).resolve(strict=True), Path(blas).resolve(strict=True)
    check_rules(spec["rules"])
    spec = dict(spec, schema="blind-plan/1", blas=str(blas), runtime=runtime(),
                parent_sha256=archive.digest(parent/"freeze.sha256"))
    # Prepare exactly once. Even a BLAS norm can differ by a bit between
    # the login machine and a compute node with a different vector ISA.
    tables = (config.static_tables(spec["base"]) if spec["stage"]=="pilot"
              else archive.read(parent/"tables.bin"))
    data = archive.pack(tables)
    spec["tables"] = sha256(data).hexdigest()
    if "pilot_tables" in spec and spec["tables"]!=spec["pilot_tables"]:
        raise ValueError("pilot tables changed")
    spec["inputs"] = _inputs(spec,tables)
    # Copy only the production entry points from the verified build.
    members = ["build/dqcp_cpu","src/cluster/chain.sbatch"]
    members += ["src/frontend/"+f for f in spec["runtime"]["frontend"]]
    raw = (parent/"freeze.sha256").read_bytes()
    if sha256(raw).hexdigest()!=spec["parent_sha256"] or (spec.get("pilot_sha256") and spec["pilot_sha256"]!=spec["parent_sha256"]):
        raise ValueError("parent snapshot changed")
    lines = raw.decode("utf8").splitlines()

    def write(work):
        release = work/"release"
        for name in members + [str(blas)]:
            path = parent/name
            if name != str(blas):
                target = release/name
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy(path, target)
                path = target
            checksum = archive.digest(path)
            if lines.count(checksum+"  "+name) != 1:
                raise ValueError("missing or changed frozen input: "+name)
            if name.startswith("src/") and archive.digest(SOURCE/name[4:]) != checksum:
                raise ValueError("launch from the matching source version")
        for label,cfg in spec["configs"].items():
            archive.write_json(release/"src"/"configs"/(label+".json"), cfg)
        archive.atomic(release/"tables.bin",data)
        archive.write_json(release/"plan.json", spec)
        files = sorted(p for p in release.rglob("*") if p.is_file())
        manifest = release/"freeze.sha256"
        with manifest.open("x", encoding="utf8", newline="\n") as stream:
            for p in files:
                print(archive.digest(p), p.relative_to(release).as_posix(), sep="  ", file=stream)
            print(archive.digest(blas), str(blas), sep="  ", file=stream)
        for p in files + [manifest]:
            p.chmod(p.stat().st_mode & ~0o222)
        pin = archive.digest(manifest)
        if spec["configs"]:
            inspect(work, pin, spec["stage"])
        return pin

    return publish(out, write, parent.parent if "pilot_sha256" in spec else parent)


def inspect(folder, pin, required=None):
    folder = Path(folder).resolve(strict=True)
    release = folder/"release"
    manifest = release/"freeze.sha256"
    if archive.digest(manifest) != pin:
        raise ValueError("wrong plan digest")
    payload = (release/"plan.json").read_bytes()
    key = sha256(payload).hexdigest()+"  plan.json"
    if manifest.read_text(encoding="utf8").splitlines().count(key) != 1:
        raise ValueError("plan checksum mismatch")
    spec = json.loads(payload)
    if (spec["schema"]!="blind-plan/1" or spec["stage"] not in ("pilot","production")
            or required and spec["stage"]!=required):
        raise ValueError("wrong stage or no pilot window")
    check_rules(spec["rules"])
    if spec["runtime"] != runtime():
        raise ValueError("analysis code or numerical environment changed")
    binding = campaign._preflight(release, Path(spec["blas"]), plan(spec))
    if (binding["release_sha256"]!=pin or
            {k:p["cfg"] for k,p in binding["points"].items()}!=spec["configs"]):
        raise ValueError("plan and frozen configurations disagree")
    return spec, binding


def dispatch(folder, pin, node):
    spec,_ = inspect(folder, pin)
    folder = Path(folder).resolve(strict=True)
    campaign.campaign(folder/"release", Path(spec["blas"]), folder/"runs", plan(spec),
                      mode="submit", node=node, expected_snapshot=pin)


def observations(folder, pin, required):
    """Load exactly the requested completed streams, with worker and attempt provenance."""
    from .plateau import from_inputs

    root = Path(folder).resolve(strict=True)/"runs"
    spec,binding = inspect(folder, pin, required)
    if load(root/"campaign.json") != binding:
        raise ValueError("campaign differs from frozen plan")
    curves, receipts, diagnostics = {}, {}, {}
    for label,point in binding["points"].items():
        inputs = []
        for cid in point["chains"]:
            path = root/label/f"chain-{cid}"
            if path.resolve(strict=True)!=path:
                raise ValueError("redirected chain")
            row = analysis._load(path)
            meta,source = row[:2]
            cfg = dict(point["cfg"],chain_id=cid)
            if (meta["config"]!=cfg or meta["versions"]!=config.VERSIONS
                    or any(source[k]!=binding[k] for k in ("binary_sha256","blas_sha256"))):
                raise ValueError("wrong chain or executable")
            if source["input_sha256"]!=spec["inputs"][label][cid]:
                raise ValueError("input bytes differ from the registered static tables or stream")
            log = load(path/"logs"/(source["attempt"]+".json"))
            runtime = spec["runtime"]
            if (log["python"].split()[0]!=runtime["python"] or log["scipy"]!=runtime["scipy"]
                    or log["numpy"]!=runtime["numpy"] or meta["numpy"]!=runtime["numpy"]):
                raise ValueError("worker version differs from registered environment")
            if ("benchmark_coretype" in log or log["status"]!="COMPLETE" or log["exit_code"]!=0
                    or log["snapshot"]!=pin
                    or log["config_sha256"]!=point["config_sha256"] or log["attempt_id"]!=source["attempt"]
                    or any(log[k]!=source[k] for k in ("run_id","binary_sha256","blas_sha256"))):
                raise ValueError("wrong launch provenance")
            inputs.append(row)
        _,curves[label] = from_inputs(inputs)
        report = analysis._analyze(inputs)
        receipts[label] = report["chains"]
        diagnostics[label] = {k:report[k] for k in ("drift","split_rhat","kish_weight_ess","influence")}
    return spec, curves, receipts, diagnostics
