"""Local SO(3) calculations with masked output. No numerical CLI output, even on errors."""
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STORE = ROOT/"scratch"/"so3_blind"
WORK = "experiments/so3_mc/"
LIB = "reference/dqcp_v2/"
MATH = ("states.py", "fields.py", "sample.py", "analyse.py")
JOBS = {"main": MATH, "repeat": MATH+("repeat.py",), "walk": MATH+("walk.py",),
        "reference": ("reference.py",)}
LIBRARIES = ("__init__.py", "native/__init__.py", "model.py", "propagator.py")
THREADS = ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS")


def require(ok):
    if not ok:
        raise ValueError("invalid blind run")


def encode(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n").encode()


def digest(payload):
    return sha256(payload).hexdigest()


def git(*args):
    return subprocess.check_output(["git", "--no-replace-objects", "-C", str(ROOT), *args], stderr=subprocess.DEVNULL)


def sources(job, commit):
    """Only code and the plan. No old output directories, tables or full checkout."""
    require(re.fullmatch("[0-9a-f]{40}", commit))
    libs = LIBRARIES+(("ed.py", "operators.py") if job == "reference" else ())
    names = [WORK+name for name in JOBS[job]+("plan.json", "plan.md")]+[LIB+name for name in libs]
    return {name: git("cat-file", "blob", commit+":"+name) for name in names}


def freeze(folder, job):
    from importlib.metadata import version
    commit = git("rev-parse", "HEAD").decode().strip()
    files = sources(job, commit)
    # Disallow silent use of an old plan in place of uncommitted edits.
    launcher = Path(__file__).read_bytes()
    require(launcher == git("cat-file", "blob", commit+":"+WORK+"blind.py"))
    require(all((ROOT/name).read_bytes() == data for name, data in files.items()))
    manifest = encode(dict(format="so3-blind/1", label=folder.name, job=job, commit=commit,
                           launcher=digest(launcher),
                           python=platform.python_version(), packages={name: version(name) for name in
                           ("numpy", "numba", "scipy", "cryptography")},
                           files={name: digest(data) for name, data in files.items()}))
    folder.mkdir(parents=True, exist_ok=False)
    (folder/"freeze.json").write_bytes(manifest)
    return digest(manifest)


# Reference has no access to a Monte Carlo input in the snapshot and does not call
# reference.main, which historically read the MC file to record its digest.
WORKER = r"""
import json, os, runpy, sys, sysconfig
from pathlib import Path
cwd = Path.cwd().resolve()
repo = Path(sys.argv[2]).resolve()
def guard(event, args):
    if event == "open" and isinstance(args[0], (str, bytes)):
        path = Path(os.fsdecode(args[0])).resolve()
        if path.is_relative_to(repo) and not path.is_relative_to(cwd):
            raise PermissionError("outside snapshot")
sys.addaudithook(guard)
sys.path += [sysconfig.get_path("purelib"), sysconfig.get_path("platlib")]
here = Path("experiments/so3_mc").resolve()
sys.path.insert(0, str(here))
out = Path("private/data").resolve()
job = sys.argv[1]
def script(name):
    sys.argv = [str(here/name), str(out)]
    runpy.run_path(str(here/name), run_name="__main__")
if job == "reference":
    import reference
    plan = json.loads((here/"plan.json").read_bytes())
    result = {}
    for n in plan["n"]:
        r, basis, states = reference.exact(n, plan)
        r["finite"] = {str(dt): reference.finite(n, plan["g"], dt, plan["fields"]["theta"],
                                                 basis, states) for dt in plan["fields"]["steps"]}
        result[n] = r
    out.mkdir()
    (out/"reference.json").write_text(json.dumps(result, allow_nan=False), encoding="utf8")
elif job == "main":
    script("sample.py")
    script("analyse.py")
else:
    script(job+".py")
if job != "reference" and "dqcp_v2.ed" in sys.modules:
    raise RuntimeError("ED contamination")
"""


def run_worker(work, job):
    env = {k: v for k, v in os.environ.items() if not k.startswith(
        ("DQCP_", "PYTHON", "NUMBA_", "OPENBLAS_", "MKL_", "OMP_"))}
    env.update({key: "1" for key in THREADS})
    env.update(TEMP=str(work), TMP=str(work), TMPDIR=str(work), NUMBA_CACHE_DIR=str(work/"cache"))
    # The result of a failed run is private too, including tracebacks and warnings.
    with (work/"private"/"worker.log").open("xb") as log:
        return subprocess.run([sys.executable, "-I", "-B", "-S", "-X", "utf8", "-c", WORKER, job, str(ROOT)],
                              cwd=work, env=env, stdin=subprocess.DEVNULL,
                              stdout=log, stderr=subprocess.STDOUT).returncode


def key_file(folder):
    return folder.parent/"_keys"/(folder.name+".key")


def seal(folder, private, pin, success):
    from cryptography.fernet import Fernet
    key = Fernet.generate_key()
    key_path = key_file(folder)
    key_path.parent.mkdir(exist_ok=True)
    with key_path.open("xb") as f:
        f.write(key)
    buf = BytesIO()
    with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(private.rglob("*")):
            if path.is_file():
                require(not path.is_symlink() and path.resolve().is_relative_to(private.resolve()))
                archive.write(path, path.relative_to(private).as_posix())
    state = "SEALED" if success else "FAILED_SEALED"
    payload = Fernet(key).encrypt(encode([pin, state])+buf.getvalue())
    require(Fernet(key).decrypt(payload) == encode([pin, state])+buf.getvalue())
    with (folder/"sealed.bin").open("xb") as f:
        f.write(payload)
    require(digest((folder/"sealed.bin").read_bytes()) == digest(payload))
    receipt = encode(dict(freeze=pin, status=state, artifact=digest(payload)))
    with (folder/"receipt.json").open("xb") as f:
        f.write(receipt)
    return state, digest(receipt)


def run(folder, pin):
    from importlib.metadata import version
    from cryptography.fernet import Fernet  # fail before the calculation if unavailable
    doc = (folder/"freeze.json").read_bytes()
    require(digest(doc) == pin)
    spec = json.loads(doc)
    require(spec["label"] == folder.name and spec["format"] == "so3-blind/1")
    require(digest(Path(__file__).read_bytes()) == spec["launcher"])
    require(spec["python"] == platform.python_version())
    require(all(version(k) == v for k, v in spec["packages"].items()))
    files = sources(spec["job"], spec["commit"])
    require(spec["files"] == {name: digest(data) for name, data in files.items()})
    require(not (folder/"EXPOSED").exists())
    (folder/"STARTED").touch(exist_ok=False)
    work = Path(tempfile.mkdtemp(dir=folder, prefix=".private-"))
    require(work.resolve().parent == folder.resolve())
    try:
        for rel, payload in files.items():
            path = work/rel
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(payload)
        private = work/"private"
        private.mkdir()
        ok = False
        try:
            code = run_worker(work, spec["job"])
            output = {"main": "estimates.json", "reference": "reference.json",
                      "repeat": "repeat.json", "walk": "walk.json"}[spec["job"]]
            ok = (code == 0 and (private/"data"/output).is_file()
                  and not (folder/"EXPOSED").exists()
                  and all((work/p).read_bytes() == b for p, b in files.items()))
        except BaseException:
            ok = False
        state, receipt = seal(folder, private, pin, ok)
    except BaseException:
        # Retain an incomplete attempt if even the private archive could not be made.
        (folder/"QUARANTINED").touch(exist_ok=True)
        raise
    require(work.resolve().parent == folder.resolve() and work.name.startswith(".private-"))
    shutil.rmtree(work)
    return state, receipt


def verify(folder, pin, release=False):
    from cryptography.fernet import Fernet
    doc = (folder/"receipt.json").read_bytes()
    require(digest(doc) == pin)
    receipt = json.loads(doc)
    require(receipt["status"] in ("SEALED", "FAILED_SEALED"))
    lock = (folder/"freeze.json").read_bytes()
    require(receipt["freeze"] == digest(lock) and json.loads(lock)["label"] == folder.name)
    payload = (folder/"sealed.bin").read_bytes()
    require(receipt["artifact"] == digest(payload))
    raw = Fernet(key_file(folder).read_bytes()).decrypt(payload)
    head, content = raw.split(b"\n", 1)
    require(json.loads(head) == [receipt["freeze"], receipt["status"]])
    with zipfile.ZipFile(BytesIO(content)) as archive:
        require(archive.testzip() is None)
        if release:
            require(not (folder/"EXPOSED").exists() and receipt["status"] == "SEALED")
            require(not (folder/"QUARANTINED").exists())
            dest = folder/"released"
            dest.mkdir(exist_ok=False)
            require(all((dest/name).resolve().is_relative_to(dest.resolve()) for name in archive.namelist()))
            archive.extractall(dest)
    return receipt["status"]


def main(args):
    action, label, *rest = args
    require(re.fullmatch("[a-z0-9][a-z0-9_-]{0,63}", label))
    folder = STORE/label
    require(folder.resolve().parent == STORE.resolve() and STORE.resolve().is_relative_to(ROOT))
    if action == "freeze":
        job, = rest
        print("FROZEN", freeze(folder, job))
    elif action == "exposed":
        require(not rest and folder.is_dir())
        (folder/"EXPOSED").touch(exist_ok=True)
        print("HANDOFF_REQUIRED")
    elif action == "run":
        pin, = rest
        state, receipt = run(folder, pin)
        print(state, receipt)
        return int(state != "SEALED")
    elif action == "verify":
        pin, = rest
        print("VERIFIED", verify(folder, pin))
    elif action == "release":
        pin, flag = rest
        require(flag == "--decisions-locked")
        verify(folder, pin, release=True)
        print("RELEASED")
    else:
        raise ValueError
    return 0


if __name__ == "__main__":
    try:
        status = main(sys.argv[1:])
    except BaseException:
        print("BLOCKED")
        status = 2
    raise SystemExit(status)
