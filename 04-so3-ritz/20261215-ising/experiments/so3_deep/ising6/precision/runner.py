"""One compute-node attempt. All child streams stay inside the envelope."""
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import resource
import runpy
import subprocess
import sys
import sysconfig
import tempfile
import time
import traceback
import zipfile

ROOT = Path.cwd()
SITE = "/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages"
ROLES = {"mc": ("quad.cpp","quad.so","libquadmath.so.0","refine.py"), "ref": (),
         "audit": ("check.py", "audit_stats.py", "score.py", "moments.py", "verify_all.py",
                    "all_check.py", "all_score.py","reference_precision.py","audit_precision.py")}


def require(x):
    if not x:
        raise RuntimeError("integrity")


def digest(b):
    return hashlib.sha256(b).hexdigest()


def environment():
    require(sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode)
    sys.path.extend([SITE, sysconfig.get_path("purelib"), sysconfig.get_path("platlib")])
    for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[name] = "1"
    os.environ["OPENBLAS_CORETYPE"] = "Haswell"
    os.environ["OMP_DYNAMIC"] = "FALSE"


def child():
    # Deny reads of sibling experiments before loading any scientific code.
    base = Path.cwd()
    def guard(event, args):
        if event != "open" or not isinstance(args[0], (str, bytes)):
            return
        p = Path(os.fsdecode(args[0])).resolve()
        if str(p).startswith("/nfs/") and not (p.is_relative_to(base) or p.is_relative_to(Path(SITE).resolve())):
            raise PermissionError("outside isolated snapshot")
    sys.addaudithook(guard)
    sys.argv = sys.argv[2:]
    runpy.run_path(sys.argv[0], run_name="__main__")


def invoke(folder, name, cmd, log, perf):
    start = time.perf_counter()
    with subprocess.Popen(cmd, cwd=folder, stdin=subprocess.DEVNULL, stdout=log, stderr=log) as p:
        pid, status, usage = os.wait4(p.pid, 0)
        p.returncode = os.waitstatus_to_exitcode(status)
        require(pid == p.pid)
    perf[name] = dict(wall=time.perf_counter()-start, user=usage.ru_utime,
                      system=usage.ru_stime, rss_kb=usage.ru_maxrss, status=p.returncode)
    require(p.returncode == 0)


def attempt(expected):
    from cryptography.fernet import Fernet
    from importlib.metadata import version
    start = time.perf_counter()
    raw = Path("manifest.json").read_bytes()
    require(digest(raw) == expected)
    m = json.loads(raw)
    role, n = m["role"], str(m["n"])
    require(m["n"] in range(4, 9) and role in ROLES)
    require(set(m["source"]) == set(ROLES[role]) | {"runner.py", "plan.md"})
    for k, sha in {**m["source"], **m["inputs"]}.items():
        require(digest(Path(k).read_bytes()) == sha)
    require("SLURM_JOB_ID" in os.environ and not ROOT.stat().st_mode & 0o077)
    (ROOT/"STARTED").touch(exist_ok=False)
    cipher = Fernet(Path("seal.key").read_bytes())
    perf = dict(host=platform.node(), job=os.environ["SLURM_JOB_ID"], manifest=expected,
                python=platform.python_version(),
                packages={k: version(k) for k in ("numpy", "scipy", "cryptography","mpmath")})
    ok = False
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        folder = Path(temp)
        with (folder/"run.log").open("xb") as log:
            try:
                require(perf["python"] == "3.9.25")
                require(perf["packages"] == dict(numpy="2.0.2", scipy="1.13.1", cryptography="36.0.1", mpmath="1.3.0"))
                for k in m["source"]:
                    (folder/k).write_bytes(Path(k).read_bytes())
                    require(digest((folder/k).read_bytes()) == m["source"][k])
                py = ["/usr/bin/python3", "-I", "-B", "-S", "runner.py", "child"]
                if role in ("mc","ref"):
                    require(m["complete"]=={role:True})
                    blob = Path(role+".sealed").read_bytes()
                    key = Path(role+".key").read_bytes()
                    with zipfile.ZipFile(io.BytesIO(Fernet(key).decrypt(blob))) as z:
                        stats = json.loads(z.read("performance.json"))
                        require(stats["manifest"]==m["parents"][role] and stats["ok"])
                        if role=="mc":
                            (folder/"original.npz").write_bytes(z.read("mc.npz"))
                        else:
                            for file in ("ed.npz","trial.npz"):
                                (folder/file).write_bytes(z.read(file))
                    if role=="mc":
                        perf["binary"] = digest((folder/"quad.so").read_bytes())
                        invoke(folder,"refine",py+["refine.py",n],log,perf)
                else:
                    complete = all(m["complete"].values())
                    for tag, files in (("mc", ["mc.npz"]), ("ref", ["ed.npz", "trial.npz"])):
                        if not complete:
                            break  # an incomplete pair must not decrypt either parent
                        blob = Path(tag+".sealed").read_bytes()
                        key = Path(tag+".key").read_bytes()
                        with zipfile.ZipFile(io.BytesIO(Fernet(key).decrypt(blob))) as z:
                            stats = json.loads(z.read("performance.json"))
                            require(stats["manifest"] == m["parents"][tag])
                            require(stats["ok"] == m["complete"][tag])
                            require(stats["ok"])
                            for output in files:
                                (folder/output).write_bytes(z.read(output))
                    if complete:
                        invoke(folder, "audit", py+["audit_precision.py", n, "mc.npz", "ed.npz",
                                                        "trial.npz", "audit.json"], log, perf)
                        invoke(folder, "score", py+["all_score.py", n], log, perf)
                    else:
                        perf["incomplete_parents"] = True
                ok = True
            except BaseException:
                log.write(traceback.format_exc().encode())
        perf["ok"] = ok
        perf["preseal_wall"] = time.perf_counter()-start
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("performance.json", json.dumps(perf, allow_nan=False))
            for path in sorted(folder.iterdir()):
                if path.is_file() and path.name not in m["source"] and path.name != "original.npz":
                    if role != "audit" or path.suffix != ".npz":
                        z.write(path, path.name)
        envelope = cipher.encrypt(buffer.getvalue())
        with open("product.sealed", "xb") as fp:
            fp.write(envelope)
    receipt = dict(manifest=expected, sealed=digest(envelope), ok=ok, job=perf["job"],
                   wall=time.perf_counter()-start,
                   self_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   child_kb=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    with open("receipt.tmp", "x") as fp:
        json.dump(receipt, fp, sort_keys=True)
    os.rename("receipt.tmp", "receipt.json")
    return 0 if ok else 1


if __name__ == "__main__":
    environment()
    if sys.argv[1] == "child":
        child()
    else:
        sys.exit(attempt(sys.argv[1]))
