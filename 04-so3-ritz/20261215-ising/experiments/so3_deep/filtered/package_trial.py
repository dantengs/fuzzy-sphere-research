"""Package the separate small-shell validation trial, with no observed data."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
NAME = "so3-symmetry-check-1.0.1"
PREFIX = "experiments/so3_deep/filtered/"


def digest(raw):
    return sha256(raw).hexdigest()


def git(*args):
    return subprocess.check_output(["git","--no-replace-objects",*args],cwd=ROOT)


def grab(path):
    b = git("cat-file","blob","HEAD:"+path)
    require((ROOT/path).read_bytes() == b)
    return b


def require(value):
    if not value:
        raise RuntimeError("package integrity")


def bundle(ticket):
    require(__debug__ and sys.flags.dont_write_bytecode and sys.flags.isolated and sys.flags.no_site)
    require(re.fullmatch("release[1-9][0-9]*",ticket))
    require(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    head = git("rev-parse","HEAD").decode().strip()
    require(Path(__file__).read_bytes()==grab(PREFIX+"package_trial.py"))
    files = {k:grab(PREFIX+k) for k in ("trial.py","filters.py","ladder.py","test_filters.py")}
    files["neutral.py"] = grab("so3_deep/validation/neutral.py")
    files["README.md"] = grab(PREFIX+"TRIAL.md")
    hashes = {path:digest(data) for path,data in files.items()}
    files["SHA256SUMS"] = "".join(f"{h}  {p}\n" for p,h in sorted(hashes.items())).encode()
    root = ROOT/"scratch"/"so3_filtered"/ticket
    root.mkdir(exist_ok=False)
    archive = root/(NAME+".zip")
    with zipfile.ZipFile(archive,"x") as z:
        for name,b in sorted(files.items()):
            obj = zipfile.ZipInfo(NAME+"/"+name,(2026,12,14,0,0,0))
            obj.compress_type = zipfile.ZIP_DEFLATED
            obj.external_attr = 0o100644 << 16
            z.writestr(obj,b)
    with zipfile.ZipFile(archive) as z:
        require(z.namelist()==sorted(NAME+"/"+p for p in files))
        require(not z.testzip())
        z.extractall(root)
    for name,b in files.items():
        require((root/NAME/name).read_bytes()==b)
    checks = {}
    for key,args,code in (("help",["--help"],0),("duplicate",["--n","4","4","--out","x.zip"],2),
                          ("bad",["--n","2","--out","x.zip"],2),("overwrite",
                           ["--n","4","--out","lock.zip"],2)):
        lock = root/NAME/"lock.zip"
        if key=="overwrite":
            lock.write_bytes(b"guard")
        proc = subprocess.run([sys.executable,"-I","-B","-S","trial.py",*args],
                              cwd=root/NAME,stdin=subprocess.DEVNULL,capture_output=True,timeout=10)
        require(proc.returncode==code and not (root/NAME/"x.zip").exists())
        if not code:
            require(b"--n" in proc.stdout and b"--out" in proc.stdout and not proc.stderr)
        else:
            require(not proc.stdout and b"error:" in proc.stderr)
        if key=="overwrite":
            require(lock.read_bytes()==b"guard")
            lock.unlink()
        checks[key] = dict(code=code,stdout=digest(proc.stdout),stderr=digest(proc.stderr))
    # Negative cases use only inert files and a synthetic path record.
    with tempfile.TemporaryDirectory(dir=root) as temp:
        folder=Path(temp)
        for k,b in files.items():
            (folder/k).write_bytes(b)
        for key in ("tampered","missing"):
            p=folder/"neutral.py"
            if key=="tampered":
                p.write_bytes(b"raise AssertionError('must never import')")
            else:
                p.unlink()
            proc=subprocess.run([sys.executable,"-I","-B","-S","trial.py","--n","3","--out","x.zip"],
                                cwd=folder,capture_output=True,timeout=10)
            require(proc.returncode==1 and not proc.stdout and
                    proc.stderr.splitlines()==[b"CONTROL STOPPED RuntimeError"] and
                    not (folder/"x.zip").exists())
            checks[key]=dict(code=proc.returncode,stdout=digest(proc.stdout),stderr=digest(proc.stderr))
    probe = """import importlib.util
spec=importlib.util.spec_from_file_location("trial","trial.py")
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
m.verify(m.Path.cwd())
paths={k:[dict(depth=i) for i in (1,2)] for k in ("S","J","T")}
for bad in ([],[dict(depth=1)],[dict(depth=2),dict(depth=1)]):
    try:
        m.render([dict(paths=dict(paths,J=bad))],(1,2))
    except RuntimeError as e:
        assert str(e)=="incomplete trajectory"
    else:
        raise AssertionError
print("OK")
"""
    proc=subprocess.run([sys.executable,"-I","-B","-S","-"],input=probe.encode(),cwd=root/NAME,
                        capture_output=True,timeout=10)
    require(proc.returncode==0 and proc.stdout.splitlines()==[b"OK"] and not proc.stderr)
    checks["incomplete"]=dict(code=proc.returncode,stdout=digest(proc.stdout),stderr=digest(proc.stderr))
    require(git("rev-parse","HEAD").decode().strip()==head)
    record = dict(commit=head,ticket=ticket,files=hashes,archive=digest(archive.read_bytes()),
                  metadata=digest(files["SHA256SUMS"]),checks=checks, version="1.0.1")
    with (HERE/(ticket+".json")).open("x",encoding="utf8",newline="\n") as f:
        json.dump(record,f,sort_keys=True,indent=2)
        f.write("\n")
    print("PACKAGED",len(files),record["archive"])


if __name__ == "__main__":
    bundle(sys.argv[1])
