"""Offline, read-only SO(3) N12 provenance and ciphertext verifier.

Python 3.9.25, standard library only. Requires a local Git executable.
No imports from the experiment, extraction, decryption, or network access.

Run from the independent worktree using:
    python -I -B -S experiments/so3_mc/n12/offline_check.py probe1 probe2

Output:
    STAGE PASS jobs=N input=N sealed=N
    STAGE FAIL
"""

import ast
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
import tarfile
import warnings
from functools import lru_cache

warnings.simplefilter("ignore")

ROOT = Path(__file__).resolve().parents[3]
EXPECTED_ROOT = Path(
    r"C:\Users\researcher\.codex\worktrees\dqcp-so3-mc\dqcp_standalone"
)

MC = "experiments/so3_mc/"
N12 = MC + "n12/"
SCALE = MC + "scale/"
LIB = "reference/dqcp_v2/"
STORE = ROOT / "scratch" / "so3_n12"

BRANCH = "refs/heads/codex/fuzzy-sphere-so3-mc"
BASE = "4ecd75fc97592c94f51c72a01a4dc4b38d458bff"
OLD_COMMIT = "1a63523402e745fff980e945cf0d08686a2277e9"
OLD_RECORD = SCALE + "n5-20261213.json"
REMOTE = "/nfs/work/researcher/dqcp_so3_n12_20261213.Kvq9VNAm"
SITE = "/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages"

PACKAGES = {
    "numpy": "2.0.2",
    "scipy": "1.13.1",
    "numba": "0.60.0",
    "llvmlite": "0.43.0",
    "cryptography": "36.0.1",
}

NAME = re.compile(r"[a-z][a-z0-9_]{0,30}")
HEX = re.compile(r"[0-9a-f]{64}")
OID = re.compile(r"[0-9a-f]{40}")
NODE = re.compile(r"[A-Za-z0-9][A-Za-z0-9.-]*")
LEAF = re.compile(r"[A-Za-z0-9_-]+\.(?:py|json|md)")
OUTPUT = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")

CHUNK = 1024 * 1024
META_LIMIT = 32 * CHUNK
ZERO = bytes(512)

LIB_FILES = {"model.py", "propagator.py", "ed.py", "operators.py"}
MC_FILES = {
    "states.py", "fields.py", "sample.py", "walk.py",
    "analyse.py", "plan.md", "reference.py",
}
SUPERVISOR = {MC + "blind.py", N12 + "engine.py", N12 + "batch.sh"}

COMMON = (
    SUPERVISOR
    | {N12 + "bundle.py", N12 + "dispatch.py"}
    | {MC + p for p in MC_FILES}
    | {LIB + p for p in LIB_FILES}
    | {SCALE + p for p in (
        "run.py", "round.json", "protocol.md", "native.py", "mc_job.py"
    )}
)

STATUS_KEYS = {
    "id", "state", "reason", "node", "elapsed", "start", "end",
    "exit_code", "cpus", "cpus_per_task", "partition",
}

RECORD_KEYS = {
    "stage", "commit", "manifest", "source_tar", "jobs",
    "timezone", "cluster", "directory", "archive", "python", "packages",
}


def need(condition):
    if not condition:
        raise ValueError()


def valid(pattern, value):
    return isinstance(value, str) and pattern.fullmatch(value) is not None


def name(value):
    need(valid(NAME, value) and not Path(value).is_reserved())
    return value


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encode(obj):
    return (
        json.dumps(
            obj, sort_keys=True, separators=(",", ":"), allow_nan=False
        ) + "\n"
    ).encode("utf-8")


def same(a, b):
    need(encode(a) == encode(b))


def no_constant(_):
    raise ValueError()


def unique(pairs):
    result = {}
    for key, value in pairs:
        need(key not in result)
        result[key] = value
    return result


def decode(data):
    obj = json.loads(
        data.decode("utf-8"),
        object_pairs_hook=unique,
        parse_constant=no_constant,
    )
    encode(obj)
    return obj


def regular(path):
    need(path.resolve(strict=True) == path)
    st = path.stat()
    need(stat.S_ISREG(st.st_mode))
    return st


def signature(st):
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns


def metadata(path):
    before = regular(path)
    need(before.st_size <= META_LIMIT)
    with path.open("rb") as f:
        need(signature(before) == signature(os.fstat(f.fileno())))
        data = f.read(META_LIMIT + 1)
        need(len(data) == before.st_size)
        need(signature(before) == signature(os.fstat(f.fileno())))
    need(signature(before) == signature(regular(path)))
    return data


def git(*args):
    env = {
        k: v for k, v in os.environ.items()
        if not k.upper().startswith("GIT_")
    }
    env.update({
        "GIT_NO_REPLACE_OBJECTS": "1",
        "GIT_OPTIONAL_LOCKS": "0",
        "GIT_NO_LAZY_FETCH": "1",
        "GIT_ALLOW_PROTOCOL": "",
        "GIT_TERMINAL_PROMPT": "0",
    })
    result = subprocess.run(
        ["git", "--no-replace-objects", "--no-optional-locks",
         "-c", "protocol.allow=never",
         "-c", "core.fsmonitor=false", *args],
        cwd=str(ROOT),
        env=env,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    need(result.returncode == 0)
    return result.stdout


def anchor():
    need(ROOT == EXPECTED_ROOT.resolve(strict=True))
    need(Path.cwd().resolve() == ROOT)
    top = git("rev-parse", "--show-toplevel").decode().strip()
    need(Path(top).resolve(strict=True) == ROOT)
    need(git("symbolic-ref", "-q", "HEAD").decode().strip() == BRANCH)
    head = git("rev-parse", "--verify", "HEAD").decode().strip()
    need(valid(OID, head))
    need(git("cat-file", "-t", head).strip() == b"commit")
    return head


def tree(commit, paths):
    need(valid(OID, commit) and paths)
    rows = git("ls-tree", "-r", "-z", commit, "--", *sorted(paths))
    entries = {}
    for row in rows.split(b"\0"):
        if not row:
            continue
        header, raw_path = row.split(b"\t", 1)
        mode, kind, oid = header.split()
        path = raw_path.decode("ascii")
        oid = oid.decode("ascii")
        need(path in paths and path not in entries)
        need(mode in (b"100644", b"100755"))
        need(kind == b"blob" and valid(OID, oid))
        entries[path] = oid
    need(set(entries) == set(paths))
    return entries


@lru_cache(maxsize=128)
def blob(oid):
    need(valid(OID, oid))
    data = git("cat-file", "blob", oid)
    need(len(data) <= META_LIMIT)
    header = b"blob " + str(len(data)).encode("ascii") + b"\0"
    need(hashlib.sha1(header + data).hexdigest() == oid)
    return data


def committed(commit, path):
    return blob(tree(commit, {path})[path])


def record_at(head, stage):
    path = N12 + "records/" + name(stage) + ".json"
    data = committed(head, path)
    need(metadata(ROOT / path) == data)
    rec = decode(data)
    need(set(rec) == RECORD_KEYS and rec["stage"] == stage)
    need(valid(OID, rec["commit"]))
    need(git("cat-file", "-t", rec["commit"]).strip() == b"commit")
    for field in ("manifest", "source_tar", "archive"):
        need(valid(HEX, rec[field]))
    need(rec["cluster"] == "ResearchCluster")
    need(rec["timezone"] == "Asia/Shanghai")
    need(rec["directory"] == REMOTE + "/" + stage)
    need(rec["python"] == "3.9.25")
    same(rec["packages"], PACKAGES)
    need(isinstance(rec["jobs"], dict) and 1 <= len(rec["jobs"]) <= 24)
    return rec


def scheduler(job):
    need(set(job) == STATUS_KEYS | {"freeze", "receipt"})
    need(type(job["id"]) is int and job["id"] > 0)
    need(job["state"] == "COMPLETED")
    need(job["exit_code"] == "0:0")
    need(job["cpus_per_task"] == "1")
    need(job["partition"] == "normal")
    need(valid(NODE, job["node"]))
    need(re.fullmatch(r"[1-9][0-9]*", job["cpus"]))
    need(isinstance(job["reason"], str))
    need(valid(HEX, job["freeze"]) and valid(HEX, job["receipt"]))

    start = datetime.datetime.strptime(job["start"], "%Y-%m-%dT%H:%M:%S")
    end = datetime.datetime.strptime(job["end"], "%Y-%m-%dT%H:%M:%S")
    match = re.fullmatch(
        r"(?:(\d+)-)?(\d+):([0-5]\d):([0-5]\d)", job["elapsed"]
    )
    need(match is not None)
    days, hours, minutes, seconds = match.groups()
    elapsed = datetime.timedelta(
        days=int(days or 0), hours=int(hours),
        minutes=int(minutes), seconds=int(seconds),
    )
    need(end >= start and end - start == elapsed)


def check_sidecars(folder, rec, order):
    jobs = rec["jobs"]
    need(len(order) == len(set(order)) and set(order) == set(jobs))

    for label, job in jobs.items():
        name(label)
        scheduler(job)

    ids = {k: str(v["id"]) for k, v in jobs.items()}
    pins = {k: v["freeze"] for k, v in jobs.items()}
    receipts = {k: v["receipt"] for k, v in jobs.items()}
    status = {
        k: {field: v[field] for field in STATUS_KEYS}
        for k, v in jobs.items()
    }
    source = {
        k: rec[k] for k in ("commit", "stage", "manifest", "source_tar")
    }
    source["jobs"] = order

    for mapping in (ids, pins, receipts):
        need(len(set(mapping.values())) == len(mapping))

    for file, expected in (
        ("source.json", source),
        ("ids.json", ids),
        ("pins.json", pins),
        ("tested.json", pins),
        ("receipts.json", receipts),
        ("status.json", status),
    ):
        same(decode(metadata(folder / file)), expected)

    return ids, pins


def compatible_states(data):
    expressions = (
        "pair", "(bits & (i-1))", "(tmp & (j-1))",
        "(pair & 3)", "(pair & 12)", "(pair & 9)",
        "(pair & 6)", "b", "(b & 3)", "(b & 5)",
    )
    for expression in expressions:
        x = expression.encode("ascii")
        old = x + b".bit_count()"
        need(data.count(old) == 1)
        data = data.replace(old, b"bin(" + x + b").count('1')")
    need(b"bit_count" not in data)
    return data


def worker_pin(engine):
    # Parse literal assignments only. Never execute the launcher.
    constants = {}
    for item in ast.parse(engine.decode("utf-8")).body:
        if isinstance(item, ast.Assign) and len(item.targets) == 1:
            target = item.targets[0]
            if isinstance(target, ast.Name) and target.id in ("SITE", "WORKER"):
                need(target.id not in constants)
                constants[target.id] = ast.literal_eval(item.value)
    need(constants["SITE"] == SITE)
    need(isinstance(constants["WORKER"], str))
    launch = "SITE = " + repr(SITE) + "\n" + constants["WORKER"]
    return sha(launch.encode("utf-8"))


def input_link(parent, label):
    name(label)
    job = parent["jobs"][label]
    need(job["state"] == "COMPLETED" and job["exit_code"] == "0:0")
    need(valid(HEX, job["freeze"]) and valid(HEX, job["receipt"]))
    need(valid(HEX, parent["manifest"]) and valid(OID, parent["commit"]))
    need(valid(NODE, job["node"]))
    need(re.fullmatch(r"[1-9][0-9]*", str(job["id"])))
    return {
        "root": parent["directory"],
        "label": label,
        "receipt": job["receipt"],
        "slurm": str(job["id"]),
        "node": job["node"],
        "freeze": job["freeze"],
        "manifest": parent["manifest"],
        "commit": parent["commit"],
    }


def source_inventory(head, rec, doc):
    stage = rec["stage"]
    commit = rec["commit"]
    spec_path = N12 + "stages/" + stage + ".json"
    cfg = decode(committed(commit, spec_path))
    need(cfg["stage"] == stage)
    need(isinstance(cfg["groups"], list) and cfg["groups"])

    paths = set(COMMON) | {spec_path}
    opaque = set()
    parents = set()
    order = []
    prior = False

    for group in cfg["groups"]:
        need(group["scope"] in {
            "prior", "control", "solver", "review", "control_review", "report"
        })
        need(isinstance(group["labels"], list) and group["labels"])
        need(isinstance(group["files"], list))
        need(len(group["files"]) == len(set(group["files"])))
        name(group["entry"])
        for label in group["labels"]:
            order.append(name(label))

        for leaf in group["files"]:
            need(valid(LEAF, leaf))
            opaque.add(N12 + leaf)

        if "plan" in group:
            need(valid(LEAF, group["plan"]))
            need(group["plan"].endswith(".json"))
            opaque.add(N12 + group["plan"])

        if group["scope"] == "prior":
            prior = True

        for source in group.get("from", []):
            parent = name(source["stage"])
            need(parent != stage)
            parents.add(parent)

    need(len(order) == len(set(order)))
    need(set(order) == set(rec["jobs"]))
    need(not opaque.intersection(paths))
    paths.update(opaque)
    paths.update(N12 + "records/" + p + ".json" for p in parents)

    if prior:
        paths.add(OLD_RECORD)

    need(set(doc["git"]) == paths)
    need(all(valid(HEX, h) for h in doc["git"].values()))

    objects = tree(commit, paths)
    unchanged = {p for p in paths if not p.startswith(N12)}
    base_objects = tree(BASE, unchanged)
    need(all(objects[p] == base_objects[p] for p in unchanged))

    # Stage-specific source bytes remain opaque. Their Git blob IDs
    # are checked while streaming the input archive.
    source = {}
    opaque_oids = {}
    for path in sorted(paths):
        if path in opaque:
            h = doc["git"][path]
            need(opaque_oids.setdefault(h, objects[path]) == objects[path])
        else:
            data = blob(objects[path])
            need(sha(data) == doc["git"][path])
            source[path] = data

    same(doc["supervisor"], {p: doc["git"][p] for p in SUPERVISOR})

    parent_records = {}
    for parent in sorted(parents):
        path = N12 + "records/" + parent + ".json"
        need(source[path] == committed(head, path))
        parent_rec = record_at(head, parent)
        for job in parent_rec["jobs"].values():
            scheduler(job)
        parent_records[parent] = parent_rec

    if prior:
        # Dispatcher-only pinned provenance metadata for legacy inputs.
        legacy = decode(source[OLD_RECORD])
        need(legacy["commit"] == OLD_COMMIT)
        parent_records[None] = legacy

    worker = worker_pin(source[N12 + "engine.py"])
    batch = source[N12 + "batch.sh"]
    need(b"#SBATCH --cpus-per-task=1" in batch.splitlines())
    need(b"#SBATCH --ntasks=1" in batch.splitlines())

    return cfg, order, source, opaque_oids, parent_records, worker


def expected_jobs(cfg, doc, source, parents):
    hashes = doc["git"]
    common = {
        LIB + "__init__.py": sha(b""),
        LIB + "native.py": hashes[SCALE + "native.py"],
    }

    state_hash = sha(compatible_states(source[MC + "states.py"]))
    jobs = {}

    for group in cfg["groups"]:
        scope = group["scope"]
        entry = group["entry"]
        interface = group.get("input", "none")
        expected = group["expect"]
        need(interface in ("none", "single", "multi"))
        need(type(group["minutes"]) is int and 1 <= group["minutes"] <= 720)
        need(type(group["mem_gib"]) is int and 1 <= group["mem_gib"] <= 16)
        need(isinstance(expected, list) and expected)
        need(len(expected) == len(set(expected)))
        need(all(valid(OUTPUT, e) and ".." not in e for e in expected))

        core = group.get("core", [])
        need(isinstance(core, list) and len(core) == len(set(core)))

        for label in group["labels"]:
            need(label not in jobs)
            files = dict(common)
            inputs = {}
            reference = (
                scope in ("control", "control_review")
                or (scope == "prior" and label == "ed")
            )

            if scope == "prior":
                need(label in ("vmc", "walk", "af04", "af02", "ed"))
                need(not group.get("from") and not core)
                need("plan" not in group)
                inputs[label] = input_link(parents[None], label)

                original = decode(source[SCALE + "round.json"])
                plan = {
                    k: v for k, v in original.items()
                    if k not in ("walk", "cache")
                }
                files[MC + "plan.json"] = sha(encode(plan))

                for leaf in ("model.py", "propagator.py"):
                    files[LIB + leaf] = hashes[LIB + leaf]

                if label == "ed":
                    files[MC + "reference.py"] = hashes[MC + "reference.py"]
                    for leaf in ("ed.py", "operators.py"):
                        files[LIB + leaf] = hashes[LIB + leaf]
                else:
                    files[MC + "states.py"] = state_hash
                    for leaf in ("fields.py", "sample.py", "analyse.py"):
                        files[MC + leaf] = hashes[MC + leaf]
                    if label == "walk":
                        files[MC + "walk.py"] = hashes[MC + "walk.py"]
                    for leaf in ("mc_job.py", "round.json"):
                        files[MC + leaf] = hashes[SCALE + leaf]
                    files[MC + "plan.md"] = sha(
                        source[SCALE + "protocol.md"]
                        + b"\n" + source[MC + "plan.md"]
                    )
            else:
                for leaf in core:
                    need(leaf in MC_FILES | LIB_FILES)
                    path = (LIB if leaf in LIB_FILES else MC) + leaf
                    files[path] = (
                        state_hash if leaf == "states.py" else hashes[path]
                    )

                if "plan" in group:
                    files[MC + "plan.json"] = hashes[N12 + group["plan"]]

                for item in group.get("from", []):
                    need(scope in ("review", "control_review", "report"))
                    parent = item["stage"]
                    need(isinstance(item["labels"], list) and item["labels"])
                    if scope == "control_review":
                        need(parent.startswith("controls"))
                        need(item["labels"] == ["$"])

                    for key in item["labels"]:
                        target = label if key == "$" else name(key)
                        alias = name(item.get("prefix", "") + target)
                        need(alias not in inputs)
                        inputs[alias] = input_link(parents[parent], target)

            for leaf in group["files"]:
                path = N12 + leaf
                files[path] = hashes[path]

            need(N12 + entry + ".py" in files)

            if not reference:
                need(not any(
                    p.rsplit("/", 1)[-1] in (
                        "ed.py", "operators.py", "reference.py"
                    ) for p in files
                ))

            if scope in ("solver", "control"):
                need(not inputs and not group.get("from"))
                need(interface == "none")

            if interface == "none":
                need(not inputs)
            elif interface == "single":
                need(len(inputs) == 1)
            else:
                need(len(inputs) > 0)

            job = {
                "entry": entry,
                "scope": scope,
                "reference": reference,
                "files": files,
                "inputs": inputs,
                "interface": interface,
                "expect": expected,
                "mem_gib": group["mem_gib"],
                "minutes": group["minutes"],
            }

            # Permit the earlier representation without an unused nodes key.
            if "nodes" in group or "nodes" in doc["jobs"][label]:
                job["nodes"] = group.get("nodes")

            jobs[label] = job

    same(jobs, doc["jobs"])
    return jobs


def archive(path, expected_digest, names, git_ids=None):
    """Hash raw tar bytes and every member in one sequential pass.

    Only plain, short-name regular-file tar members are accepted.
    No PAX overrides, sparse entries, links or concatenated archives.
    """
    before = regular(path)
    need(before.st_size >= 1024 and before.st_size % 512 == 0)
    need(valid(HEX, expected_digest))
    git_ids = git_ids or {}
    need(set(git_ids) <= names)

    whole = hashlib.sha256()
    found = {}
    remaining = before.st_size

    with path.open("rb") as f:
        need(signature(before) == signature(os.fstat(f.fileno())))

        def take(size):
            nonlocal remaining
            need(0 <= size <= remaining and size <= CHUNK)
            data = f.read(size)
            need(len(data) == size)
            whole.update(data)
            remaining -= size
            return data

        while True:
            header = take(512)
            if header == ZERO:
                need(take(512) == ZERO)
                while remaining:
                    need(not take(min(CHUNK, remaining)).strip(b"\0"))
                break

            need(header[156:157] in (b"0", b"\0"))
            need(header[257:262] == b"ustar")

            info = tarfile.TarInfo.frombuf(header, "ascii", "strict")
            key = info.name

            need(key in names and key not in found)
            need(header[:100] == key.encode("ascii").ljust(100, b"\0"))
            need(not info.linkname)
            need(0 <= info.size <= remaining)

            if key.endswith("/sealed.bin"):
                need(info.size > 0)

            digest = hashlib.sha256()
            git_hash = None
            if key in git_ids:
                git_hash = hashlib.sha1()
                git_hash.update(
                    b"blob " + str(info.size).encode("ascii") + b"\0"
                )

            left = info.size
            while left:
                chunk = take(min(left, CHUNK))
                digest.update(chunk)
                if git_hash is not None:
                    git_hash.update(chunk)
                left -= len(chunk)

            padding = (-info.size) % 512
            if padding:
                need(take(padding) == bytes(padding))

            if git_hash is not None:
                need(git_hash.hexdigest() == git_ids[key])

            found[key] = digest.hexdigest()

        need(not f.read(1))
        need(signature(before) == signature(os.fstat(f.fileno())))

    need(signature(before) == signature(regular(path)))
    need(set(found) == names)
    need(whole.hexdigest() == expected_digest)
    return found


def verify(head, stage, used_ids):
    folder = STORE / stage
    need(folder.resolve(strict=True) == folder and folder.is_dir())
    rec = record_at(head, stage)

    manifest_bytes = metadata(folder / "manifest.json")
    need(sha(manifest_bytes) == rec["manifest"])
    doc = decode(manifest_bytes)
    need(encode(doc) == manifest_bytes)

    need(set(doc) == {
        "format", "stage", "commit", "base", "jobs", "supervisor", "git"
    })
    need(doc["format"] == "so3-cluster/1")
    need(doc["stage"] == stage and doc["commit"] == rec["commit"])
    need(doc["base"] == BASE)
    need(set(doc["jobs"]) == set(rec["jobs"]))

    cfg, order, source, opaque, parents, worker = source_inventory(
        head, rec, doc
    )
    ids, pins = check_sidecars(folder, rec, order)
    need(not used_ids.intersection(ids.values()))

    jobs = expected_jobs(cfg, doc, source, parents)

    input_expected = {"manifest.json": rec["manifest"]}
    input_expected.update(doc["supervisor"])

    for label, job in jobs.items():
        requested = job.get("nodes")
        if requested is not None:
            need(valid(NODE, requested))
            need(rec["jobs"][label]["node"] == requested)

        for digest in job["files"].values():
            need(valid(HEX, digest))
            input_expected["objects/" + digest] = digest

        freeze = {
            "format": "so3-n12/1",
            "label": label,
            "commit": rec["commit"],
            "manifest": rec["manifest"],
            "stage": stage,
            "job": job,
            "worker": worker,
            "python": "3.9.25",
            "packages": PACKAGES,
        }
        need(sha(encode(freeze)) == pins[label])

    git_ids = {"objects/" + h: oid for h, oid in opaque.items()}

    input_actual = archive(
        folder / "input.tar", rec["source_tar"],
        set(input_expected), git_ids,
    )
    need(input_actual == input_expected)

    names = {"manifest.json", "tested.json", "submitted.ids"}
    for label in jobs:
        prefix = "scratch/so3_blind/" + label + "/"
        names.update(prefix + leaf for leaf in (
            "freeze.json", "receipt.json", "sealed.bin", "VERIFIED"
        ))

    sealed = archive(folder / "sealed.tar", rec["archive"], names)

    need(sealed["manifest.json"] == rec["manifest"])
    need(sealed["tested.json"] == sha(encode(pins)))

    submitted = "".join(
        label + " " + ids[label] + "\n" for label in sorted(ids)
    ).encode("ascii")
    need(sealed["submitted.ids"] == sha(submitted))

    artifacts = set()
    for label, job in rec["jobs"].items():
        prefix = "scratch/so3_blind/" + label + "/"
        artifact = sealed[prefix + "sealed.bin"]
        need(artifact not in artifacts)
        artifacts.add(artifact)

        need(sealed[prefix + "freeze.json"] == job["freeze"])

        expected_receipt = encode({
            "status": "SEALED",
            "freeze": job["freeze"],
            "artifact": artifact,
        })
        receipt = sha(expected_receipt)

        need(receipt == job["receipt"])
        need(sealed[prefix + "receipt.json"] == receipt)
        need(sealed[prefix + "VERIFIED"] == sha(
            (receipt + "\n").encode("ascii")
        ))

    used_ids.update(ids.values())
    return len(jobs), len(input_actual), len(sealed)


def main(args):
    if not args:
        print("- FAIL")
        return 1

    try:
        head = anchor()
    except BaseException:
        head = None

    failed = False
    seen = set()
    used_ids = set()

    for raw in args:
        stage = "-"
        try:
            stage = name(raw)
            need(head is not None)
            need(stage not in seen)
            seen.add(stage)
            jobs, inputs, sealed = verify(head, stage, used_ids)
            print(
                "{} PASS jobs={} input={} sealed={}".format(
                    stage, jobs, inputs, sealed
                ),
                flush=True,
            )
        except BaseException:
            failed = True
            print(stage + " FAIL", flush=True)

    return int(failed)


if __name__ == "__main__":
    try:
        result = main(sys.argv[1:])
    except BaseException:
        result = 1
    sys.exit(result)
