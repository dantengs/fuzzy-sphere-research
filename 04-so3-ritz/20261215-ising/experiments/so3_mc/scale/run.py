"""Blind Slurm adapter. Run with system python3 -I -B -S from the extracted bundle."""
import json
import os
from pathlib import Path
import platform
import sys
import sysconfig

HERE = Path(__file__).resolve().parent
SITE = "/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages"
sys.path += [SITE, sysconfig.get_path("purelib"), sysconfig.get_path("platlib")]
sys.path.insert(0, str(HERE.parent))
import blind
from blind import WORK, LIB, digest, encode, require, ROOT, STORE
from importlib.metadata import version


def load(pin):
    raw = (ROOT/"manifest.json").read_bytes()
    require(digest(raw) == pin)
    spec = json.loads(raw)
    for p, h in spec["files"].items():
        require(digest((ROOT/p).read_bytes()) == h)
    require(HERE == ROOT/"experiments"/"so3_mc"/"scale")
    return spec, json.loads((HERE/"round.json").read_bytes())


def compat(src):
    # CPython 3.9 has no int.bit_count. Only rewrite the known calls, before freezing.
    for x in ("pair", "(bits & (i-1))", "(tmp & (j-1))", "(pair & 3)", "(pair & 12)",
              "(pair & 9)", "(pair & 6)", "b", "(b & 3)", "(b & 5)"):
        old = x.encode() + b".bit_count()"
        require(src.count(old) == 1)
        src = src.replace(old, b"bin("+x.encode()+b").count('1')")
    require(b"bit_count" not in src)
    return src


def env_info():
    return {name: version(name) for name in ("numpy", "numba", "llvmlite", "scipy", "cryptography")}


def preflight():
    # Purely synthetic bit counts and encryption round-trip. No estimator imports.
    import numpy, numba, scipy, llvmlite
    from cryptography.fernet import Fernet
    for x in range(1 << 16):
        require(bin(x).count("1") == sum((x >> k) & 1 for k in range(16)))
    cipher = Fernet(Fernet.generate_key())
    require(cipher.decrypt(cipher.encrypt(b"fixture")) == b"fixture")
    print("PREFLIGHT_OK", platform.python_version(), env_info())

JOBS = {"vmc": "main", "walk": "walk", "af04": "main", "af02": "main", "ed": "reference"}
ORIGINAL = blind.WORKER
BLAS = ("BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def snapshot(label, config):
    job = JOBS[label]
    names = [WORK+p for p in blind.JOBS[job]] + [LIB+"model.py", LIB+"propagator.py"]
    if job == "reference":
        names += [LIB+"ed.py", LIB+"operators.py"]
    files = {p: (ROOT/p).read_bytes() for p in names}
    files[LIB+"__init__.py"] = b""
    files[LIB+"native.py"] = (HERE/"native.py").read_bytes()
    files[WORK+"plan.json"] = encode({k: v for k, v in config.items() if k not in ("walk", "cache")})
    if job != "reference":
        files[WORK+"plan.md"] = (HERE/"protocol.md").read_bytes() + b"\n" + (HERE.parent/"plan.md").read_bytes()
        files[WORK+"states.py"] = compat(files[WORK+"states.py"])
        for path in ("mc_job.py", "round.json"):
            files[WORK+path] = (HERE/path).read_bytes()
        require(not any(p.endswith(("/reference.py", "/ed.py", "/operators.py")) for p in files))
    return files


def worker(label, dry=False):
    # Preserve the upstream audit hook and the isolated Python flags.
    body = ORIGINAL.replace("sys.path += [sysconfig.", "sys.path += ["+repr(SITE)+", sysconfig.")
    require(SITE in body and 'if job == "reference":' in body)
    if dry:
        check = ("import reference" if label == "ed" else
                 "import mc_job, sample, states, analyse\nassert sample.fields.QuadratureStrang2")
        if label == "walk":
            check += "\nimport walk"
        return body.split('if job == "reference":')[0]+check+"\n"
    if label == "ed":
        return body.split('elif job == "main":')[0]
    return body.split('if job == "reference":')[0]+f'''
sys.argv = [str(here/"mc_job.py"), str(out), {label!r}]
runpy.run_path(sys.argv[0], run_name="__main__")
if "dqcp_v2.ed" in sys.modules or "reference" in sys.modules:
    raise RuntimeError("ED contamination")
'''


def check_imports(label, files):
    import tempfile
    with tempfile.TemporaryDirectory(dir=STORE, prefix=".preflight-") as tmp:
        work = Path(tmp)
        (work/"private").mkdir()
        for p, data in files.items():
            dest = work/p
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
        blind.WORKER = worker(label, dry=True)
        require(blind.run_worker(work, JOBS[label]) == 0)


def lock(label, spec, pin, files):
    return encode(dict(format="so3-blind/1", label=label, job=JOBS[label], commit=spec["commit"],
                       launcher=digest(Path(blind.__file__).read_bytes()), manifest=pin,
                       worker=digest(worker(label).encode()), python=platform.python_version(),
                       packages=env_info(), files={k: digest(b) for k, b in files.items()}))


def main(args):
    os.umask(0o077)
    os.environ.update({key: "1" for key in blind.THREADS+BLAS})
    action, pin, *extra = args
    spec, config = load(pin)
    require(ROOT.stat().st_mode & 0o077 == 0)
    require(sys.flags.isolated and sys.flags.no_site and not sys.flags.optimize)
    if action == "prepare":
        require(not extra)
        preflight()
        STORE.mkdir(parents=True, exist_ok=False)
        checked = set()
        frozen = {}
        for label, job in JOBS.items():
            files = snapshot(label, config)
            if job not in checked:
                check_imports(label, files)
                checked.add(job)
            frozen[label] = lock(label, spec, pin, files)
        for label, data in frozen.items():
            folder = STORE/label
            folder.mkdir()
            (folder/"freeze.json").write_bytes(data)
            print("FROZEN", label, digest(data))
        return
    label, expected = extra
    folder = STORE/label
    if action == "verify":
        print("VERIFIED", label, blind.verify(folder, expected))
        return
    require(action == "run" and os.environ.get("SLURM_JOB_ID"))
    require(os.environ.get("SLURM_CPUS_PER_TASK") == "1")
    require(not (folder/"QUARANTINED").exists() and not (folder/"STARTED").exists())
    files = snapshot(label, config)
    require(digest(lock(label, spec, pin, files)) == expected)
    blind.WORKER = worker(label)

    def sources(job, commit):
        require(job == JOBS[label] and commit == spec["commit"])
        return files

    blind.sources = sources
    status, receipt = blind.run(folder, expected)
    require(blind.verify(folder, receipt) == status)
    require(status == "SEALED")
    with (folder/"VERIFIED").open("x") as f:
        f.write(receipt+"\n")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except BaseException:
        print("BLOCKED", file=sys.stderr)
        sys.exit(1)
