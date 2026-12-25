"""One-shot, pinned Slurm execution, with a distinct snapshot for each worker."""
from importlib.metadata import version
from io import BytesIO
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import sysconfig
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
SITE = "/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages"
sys.path += [str(HERE.parent), SITE, sysconfig.get_path("purelib"), sysconfig.get_path("platlib")]
import blind
from blind import ROOT, STORE, digest, encode, require

EXTRA = ("BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
BATCH = "experiments/so3_mc/n12/batch.sh"
WORKER = r"""
import os, sys, sysconfig, json, importlib
from pathlib import Path
cwd = Path.cwd().resolve()
site = Path(SITE).resolve()
home = Path("/nfs/work/researcher")

def guard(event, args):
    if event in ("open", "os.listdir", "os.scandir") and isinstance(args[0], (str, bytes)):
        p = Path(os.fsdecode(args[0])).resolve()
        if p.is_relative_to(home) and not (p.is_relative_to(cwd) or p.is_relative_to(site)):
            raise PermissionError("outside snapshot")
    if event in ("os.system", "socket.connect"):
        raise PermissionError("worker isolation")

sys.addaudithook(guard)
sys.path += [str(site), sysconfig.get_path("purelib"), sysconfig.get_path("platlib")]
mc = cwd/"experiments"/"so3_mc"
sys.path[0:0] = [str(mc/"n12"), str(mc), str(cwd/"reference")]
# A synthetic path in the parent's namespace must be inaccessible even if absent.
try:
    (cwd.parent/"__outside_snapshot__").read_bytes()
except PermissionError:
    pass
else:
    raise RuntimeError("unsafe path")
assert all(os.environ.get(k) == "1" for k in (
    "OMP_NUM_THREADS", "NUMBA_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
    "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"))
config = json.loads((cwd/"task.json").read_bytes())
label = sys.argv[1]
assert label == config["label"] and __debug__
out = cwd/"private"/"data"
out.mkdir()
entry = importlib.import_module(config["entry"])
inputs = {k: cwd/"inputs"/k for k in config["sources"]}
if config["interface"] == "none":
    assert not inputs
    entry.run(label, out)
elif config["interface"] == "single":
    assert len(inputs) == 1
    entry.run(label, next(iter(inputs.values())), out)
elif config["interface"] == "multi":
    entry.run(label, inputs, out)
else:
    raise ValueError("unknown interface")
if not config["reference"]:
    assert not set(("dqcp_v2.ed", "dqcp_v2.operators", "reference")).intersection(sys.modules)
from threadpoolctl import threadpool_info
import resource, hashlib
info = threadpool_info()
for lib in info:
    if lib["user_api"] == "blas":
        assert lib["num_threads"] == 1
        lib["hash"] = hashlib.sha256(Path(lib["filepath"]).read_bytes()).hexdigest()
usage = resource.getrusage(resource.RUSAGE_SELF)
record = dict(blas=info, numba_threads=(sys.modules["numba"].get_num_threads()
              if "numba" in sys.modules else None), peak_kib=usage.ru_maxrss,
              user_seconds=usage.ru_utime, system_seconds=usage.ru_stime,
              cpu=next(line.split(":",1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                       if line.startswith("model name")))
(cwd/"metrics.json").write_text(json.dumps(record, allow_nan=False))
"""


def meta(pin):
    doc = (ROOT/"manifest.json").read_bytes()
    require(digest(doc) == pin)
    obj = json.loads(doc)
    require(environment() == {"python": "3.9.25", "packages": {
        "numpy": "2.0.2", "numba": "0.60.0", "llvmlite": "0.43.0",
        "scipy": "1.13.1", "cryptography": "36.0.1"}})
    require(obj["format"] == "so3-cluster/1" and ROOT.name == obj["stage"])
    require(version("threadpoolctl") == "3.6.0")
    require(ROOT.stat().st_mode & 0o077 == 0 and sys.flags.isolated and sys.flags.no_site and __debug__)
    for p, h in obj["supervisor"].items():
        require(digest((ROOT/p).read_bytes()) == h)
    return obj


def check_blob(h):
    data = (ROOT/"objects"/h).read_bytes()
    require(digest(data) == h)
    return data


def environment():
    return dict(python=platform.python_version(), packages={n: version(n) for n in
                ("numpy", "numba", "llvmlite", "scipy", "cryptography")})


def launch_code():
    return "SITE = "+repr(SITE)+"\n"+WORKER


def freeze(doc, pin, label):
    job = doc["jobs"][label]
    return encode(dict(format="so3-n12/1", label=label, commit=doc["commit"], manifest=pin,
                       stage=doc["stage"], job=job, worker=digest(launch_code().encode()),
                       **environment()))


def direct_pair(job, label, node, number, proof, source=None):
    """Require the proof's authenticated job and the exact original producer on one node."""
    require(label in ("dmain", "drep") and job["entry"] == "direct_verify")
    require(set(job["inputs"]) == {label})
    producer = job["inputs"][label]
    require(producer["label"] == label and producer["node"] == job["nodes"] == node)
    require(producer["slurm"] != number and proof["slurm_job_id"] == number)
    require(proof["node"].split(".")[0] == node)
    if proof.get("slurm_node") is not None:
        require(proof["slurm_node"].split(".")[0] == node)
    require(proof["status"] == "PASS" and proof["phase"] == "COMPLETE")
    require(proof["label"] == label and proof["verification_only"] is True)
    require(proof["certifies_physical_spectrum"] is False)
    require(proof["validator_sha256"] == job["files"]["experiments/so3_mc/n12/direct_verify.py"])
    require(proof["replayed"] == {k: 64 for k in ("f1","f2","j1","j2")})
    if source is not None:
        require(producer == source)


def direct_links(job, label):
    """Recheck both lanes without reading a worker's private numerical files."""
    links = job["inputs"]
    if job["entry"] == "direct_verify":
        require(label in ("dmain", "drep") and set(links) == {label})
        require(job["nodes"] == links[label]["node"] and links[label]["label"] == label)
    elif job["entry"] == "direct_join":
        require(label == "directjoin" and set(links) == {"dmain","drep","proof_dmain","proof_drep"})
        require(len({s["slurm"] for s in links.values()}) == 4)
        require(len({s["receipt"] for s in links.values()}) == 4)
        for k in ("dmain", "drep"):
            source, audit = links[k], links["proof_"+k]
            require(source["label"] == audit["label"] == k and source["node"] == audit["node"])
            path = Path(audit["root"])/"scratch"/"so3_blind"/k/"freeze.json"
            raw = path.read_bytes()
            require(digest(raw) == audit["freeze"])
            verifier = json.loads(raw)["job"]
            require(verifier["entry"] == "direct_verify" and verifier["nodes"] == source["node"])
            require(verifier["inputs"] == {k: source})
            for name in ("direct.py", "direct_verify.py", "direct.json"):
                p = "experiments/so3_mc/n12/"+name
                require(verifier["files"][p] == job["files"][p])


def prepare(doc, pin):
    from cryptography.fernet import Fernet
    key = Fernet(Fernet.generate_key())
    require(key.decrypt(key.encrypt(b"synthetic")) == b"synthetic")
    frozen = {}
    for label, job in doc["jobs"].items():
        direct_links(job, label)
        for p, h in job["files"].items():
            data = check_blob(h)
            if p.endswith(".py"):
                compile(data, p, "exec")
        for spec in job["inputs"].values():
            parent = Path(spec["root"])/"scratch"/"so3_blind"/spec["label"]
            require(digest((parent/"receipt.json").read_bytes()) == spec["receipt"])
            require(digest((parent/"freeze.json").read_bytes()) == spec["freeze"])
        frozen[label] = freeze(doc, pin, label)
    STORE.mkdir(exist_ok=False, parents=True)
    for label, b in frozen.items():
        folder = STORE/label
        folder.mkdir()
        (folder/"freeze.json").write_bytes(b)
    print(json.dumps({k: digest(v) for k, v in frozen.items()}))


def payload(parent, receipt_pin, freeze_pin):
    from cryptography.fernet import Fernet
    require(not any((parent/k).exists() for k in ("EXPOSED", "QUARANTINED", "released")))
    require((parent/"VERIFIED").read_bytes() == (receipt_pin+"\n").encode())
    rec = (parent/"receipt.json").read_bytes()
    lock = (parent/"freeze.json").read_bytes()
    require(digest(lock) == freeze_pin and digest(rec) == receipt_pin)
    require(json.loads(lock)["label"] == parent.name)
    b = (parent/"sealed.bin").read_bytes()
    require(json.loads(rec) == dict(status="SEALED", freeze=freeze_pin, artifact=digest(b)))
    raw = Fernet(blind.key_file(parent).read_bytes()).decrypt(b)
    head, data = raw.split(b"\n", 1)
    require(json.loads(head) == [freeze_pin, "SEALED"])
    return data


def validate_outputs(z, expected, number, node, freeze_pin, task_hash):
    """Only authenticated outputs. Schema/estimand checks also run in independent review jobs."""
    require(sorted(z.namelist()) == sorted(["worker.log", "runtime.json"]+["data/"+k for k in expected]))
    rt = json.loads(z.read("runtime.json"))
    require(rt["job"] == number and rt["node"].split(".")[0] == node.split(".")[0])
    require(rt["returncode"] == 0 and rt["threads"] == 1)
    require(rt["freeze"] == freeze_pin and rt["task"] == task_hash)
    for k in expected:
        raw = z.read("data/"+k)
        require(len(raw) > 0)
        if k.endswith(".json"):
            value = json.loads(raw, parse_constant=lambda _: require(False))
            require(isinstance(value, (list, dict)) and value)
        elif k.endswith(".npz"):
            with zipfile.ZipFile(BytesIO(raw)) as arr:
                names = arr.namelist()
                require(names and len(names) == len(set(names)) and arr.testzip() is None)
                require(all(s.endswith(".npy") and "/" not in s for s in names))


def task_bytes(label, job):
    return encode(dict(label=label, entry=job["entry"], reference=job["reference"],
                       interface=job["interface"], sources=list(job["inputs"])))


def verify_result(parent, pin, number, node):
    freeze_pin = digest((parent/"freeze.json").read_bytes())
    lock = json.loads((parent/"freeze.json").read_bytes())
    job = lock["job"]
    require(not list(parent.glob(".private-*")))
    data = payload(parent, pin, freeze_pin)
    with zipfile.ZipFile(BytesIO(data)) as z:
        validate_outputs(z, job["expect"], number, node, freeze_pin,
                         digest(task_bytes(parent.name, job)))
        metrics = json.loads(z.read("runtime.json"))["metrics"]
        require(metrics["cpu"] and metrics["peak_kib"] > 0 and metrics["numba_threads"] in (1, None))
        if job["entry"] == "direct_verify":
            direct_pair(job, parent.name, node, number, json.loads(z.read("data/audit.json")))
        if job["entry"] == "canary":
            import numpy as np
            proof = json.loads(z.read("data/audit.json"))
            require(proof["type"] == "fixture" and proof["isolated"] and proof["mac_checked"]
                    and proof["tamper_rejected"])
            with np.load(BytesIO(z.read("data/raw.npz")), allow_pickle=False) as f:
                require(f.files == ["values"] and f["values"].shape == (4, 5))
                require(f["values"].dtype == np.dtype("<f8"))
                require(digest(f["values"].tobytes()) ==
                        "a16baffd799c068f77b6ca9229994700c5cec207e6703150739e8cf7b504a97b")
            for rec, frozen in (("0"*64, freeze_pin), (pin, "0"*64)):
                try:
                    payload(parent, rec, frozen)
                except ValueError:
                    continue
                raise ValueError("accepted wrong PIN")


def stage_input(spec, dest, producer=None):
    parent = Path(spec["root"])/"scratch"/"so3_blind"/spec["label"]
    data = payload(parent, spec["receipt"], spec["freeze"])
    lock = json.loads((parent/"freeze.json").read_bytes())
    require(lock["manifest"] == spec["manifest"] and lock["commit"] == spec["commit"])
    dest.mkdir(parents=True)
    files = {}
    with zipfile.ZipFile(BytesIO(data)) as z:
        if lock["format"] == "so3-n12/1":
            job = lock["job"]
            validate_outputs(z, job["expect"], spec["slurm"], spec["node"], spec["freeze"],
                             digest(task_bytes(spec["label"], job)))
            if job["entry"] == "direct_verify":
                require(producer is not None)
                direct_pair(job, spec["label"], spec["node"], spec["slurm"],
                            json.loads(z.read("data/audit.json")), producer)
        else:
            require(lock["format"] == "so3-blind/1" and lock["commit"] ==
                    "1a63523402e745fff980e945cf0d08686a2277e9")
            names = z.namelist()
            require(len(names) == len(set(names)) and "worker.log" in names)
            require(all(k == "worker.log" or re.fullmatch(r"data/[A-Za-z0-9_]+\.(npz|json)", k)
                        for k in names))
            members = {name[5:]: digest(z.read(name)) for name in names if name.startswith("data/")}
            os.environ["SO3_N5_INVENTORY_SHA256"] = digest(encode(dict(
                label=spec["label"], receipt=spec["receipt"], files=members)))
        for name in z.namelist():
            if not name.startswith("data/"):
                continue
            p = dest/name[5:]
            require(p.resolve().is_relative_to(dest.resolve()) and not p.exists())
            p.parent.mkdir(exist_ok=True, parents=True)
            content = z.read(name)
            p.write_bytes(content)
            p.chmod(0o400)
            files[p] = digest(content)
    require(files)
    return files


def execute(doc, pin, label, expected):
    job = doc["jobs"][label]
    folder = STORE/label
    lock = freeze(doc, pin, label)
    require(lock == (folder/"freeze.json").read_bytes() and digest(lock) == expected)
    require(os.getenv("SLURM_JOB_ID") and os.getenv("SLURM_CPUS_PER_TASK") == "1")
    require(not any((folder/k).exists() for k in ("QUARANTINED", "EXPOSED", "receipt.json")))
    (folder/"STARTED").touch(exist_ok=False)
    work = Path(tempfile.mkdtemp(prefix=".private-", dir=folder)).resolve()
    require(work.parent == folder.resolve())
    private = work/"private"
    private.mkdir()
    ok = False
    try:
        sources = {}
        for p, h in job["files"].items():
            dest = work/p
            require(dest.resolve().is_relative_to(work))
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(check_blob(h))
            dest.chmod(0o400)
            sources[dest] = h
        direct_links(job, label)
        if job["entry"] == "direct_verify":
            require(platform.node().split(".")[0] == job["nodes"])
        for k, spec in job["inputs"].items():
            producer = (job["inputs"][spec["label"]] if job["entry"] == "direct_join"
                        and k.startswith("proof_") else None)
            sources.update(stage_input(spec, work/"inputs"/k, producer))
        task = task_bytes(label, job)
        (work/"task.json").write_bytes(task)
        sources[work/"task.json"] = digest(task)
        blind.WORKER = launch_code()
        code = blind.run_worker(work, label)
        (private/"runtime.json").write_bytes(encode(dict(
            job=os.environ["SLURM_JOB_ID"], node=platform.node(), cpu=platform.machine(),
            threads=1, affinity=sorted(os.sched_getaffinity(0)), returncode=code,
            metrics=json.loads((work/"metrics.json").read_bytes()) if code == 0 else None,
            task=digest(task), freeze=expected)))
        ok = (code == 0 and not (folder/"EXPOSED").exists() and
              sorted(p.name for p in (private/"data").iterdir()) == sorted(job["expect"]) and
              all(digest(p.read_bytes()) == h for p, h in sources.items()) and
              all((private/"data"/f).is_file() and (private/"data"/f).stat().st_size > 0
                  for f in job["expect"]))
    except BaseException:
        ok = False
    status, receipt = blind.seal(folder, private, expected, ok)
    require(blind.verify(folder, receipt) == status)
    require(work.parent == folder.resolve() and work.name.startswith(".private-"))
    shutil.rmtree(work)
    require(status == "SEALED")
    with (folder/"VERIFIED").open("x") as f:
        f.write(receipt+"\n")


def submit(doc, pin, pins, test):
    require(set(pins) == set(doc["jobs"]))
    commands = {}
    for label, job in doc["jobs"].items():
        f = STORE/label
        lock = freeze(doc, pin, label)
        require(lock == (f/"freeze.json").read_bytes() and digest(lock) == pins[label])
        require(not (f/"STARTED").exists() and not (f/"QUARANTINED").exists())
        args = ["sbatch", "--test-only" if test else "--parsable", "--job-name=so3_"+label,
                "--mem="+str(job["mem_gib"])+"G", "--time="+str(job["minutes"])]
        if job.get("nodes"):
            args.append("--nodelist="+job["nodes"])
        commands[label] = args+[BATCH, pin, label, pins[label]]
    if not test:
        require((ROOT/"tested.json").read_bytes() == encode(pins))
        (ROOT/"submit-once").touch(exist_ok=False)
    for label, command in commands.items():
        line = subprocess.check_output(command, stderr=subprocess.STDOUT, text=True).strip()
        if not test:
            number = line.split(";")[0]
            require(number.isdigit())
            with (ROOT/"submitted.ids").open("a") as f:
                f.write(label+" "+number+"\n")
            print(label, number, flush=True)
        else:
            print(label, "REQUEST_OK", flush=True)
    if test:
        with (ROOT/"tested.json").open("xb") as f:
            f.write(encode(pins))


def main():
    os.umask(0o077)
    os.environ.update({k: "1" for k in blind.THREADS+EXTRA})
    action, pin, *args = sys.argv[1:]
    doc = meta(pin)
    if action == "prepare":
        prepare(doc, pin)
    elif action in ("test", "submit"):
        submit(doc, pin, dict(a.split("=") for a in args), action == "test")
    elif action == "run":
        execute(doc, pin, *args)
    elif action == "verify":
        label, expected, number, node = args
        folder = STORE/label
        require((folder/"freeze.json").read_bytes() == freeze(doc, pin, label))
        require(blind.verify(folder, expected) == "SEALED")
        verify_result(folder, expected, number, node)
        print("VERIFIED", label)
    else:
        raise ValueError()


if __name__ == "__main__":
    try:
        main()
    except BaseException:
        sys.exit("BLOCKED")
