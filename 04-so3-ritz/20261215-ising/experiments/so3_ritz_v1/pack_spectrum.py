"""Package the pinned solver and its standalone calibration, with no observed data."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
NAME = "so3-spectrum-1.0.0"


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
    require(re.fullmatch("spectrum[1-9][0-9]*",ticket))
    require(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    head = git("rev-parse","HEAD").decode().strip()
    require(Path(__file__).read_bytes()==grab("experiments/so3_ritz_v1/pack_spectrum.py"))
    release = json.loads(grab("experiments/so3_ritz_v1/build3.json"))
    files = {}
    for key,sha in release["files"].items():
        name = "so3_ritz/"+key
        files[name] = grab(name)
        require(digest(files[name])==sha)
    for key in ("README.md","dimensions.py","verify_dimensions.py"):
        files[key] = grab("so3_dimensions/"+key)
    files["dimensions.md"] = grab("experiments/so3_ritz_v1/dimensions.md")
    hashes = {path:digest(data) for path,data in files.items()}
    files["SHA256SUMS"] = "".join(f"{h}  {p}\n" for p,h in sorted(hashes.items())).encode()
    root = ROOT/"scratch"/"so3_ritz_v1"/ticket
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
    for key,cmd in (("cli",["dimensions.py","--help"]),
                    ("solver",["so3_ritz/run.py","--version"]),
                    ("duplicate",["dimensions.py","--n","3","3","--out","x.csv"]),
                    ("overwrite",["dimensions.py","--n","3","--out","README.md"]),
                    ("manufactured",["so3_ritz/tests/test_api.py","-v"])):
        proc = subprocess.run([sys.executable,"-I","-B","-S",*cmd],cwd=root/NAME,
                              stdin=subprocess.DEVNULL,capture_output=True)
        for ext in ("stdout","stderr"):
            buf = getattr(proc,ext)
            (root/(key+"."+ext)).write_bytes(buf)
        require(proc.returncode=={"duplicate":1,"overwrite":2}.get(key,0))
        if key in ("duplicate","overwrite"):
            require(not (root/NAME/"x.csv").exists())
            require((root/NAME/"README.md").read_bytes()==files["README.md"])
        if key=="cli":
            require(b"--n" in proc.stdout and b"--out" in proc.stdout)
        if key=="solver":
            require(proc.stdout.strip()==b"1.0.0")
        if key=="manufactured":
            require(b"Ran 6 tests" in proc.stderr and b"OK" in proc.stderr)
        checks[key] = dict(code=proc.returncode,stdout=digest(proc.stdout),stderr=digest(proc.stderr))
    require(git("rev-parse","HEAD").decode().strip()==head)
    record = dict(commit=head,ticket=ticket,files=hashes,archive=digest(archive.read_bytes()),
                  metadata=digest(files["SHA256SUMS"]),checks=checks, version="1.0.0")
    with (HERE/(ticket+".json")).open("x",encoding="utf8",newline="\n") as f:
        json.dump(record,f,sort_keys=True,indent=2)
        f.write("\n")
    print("PACKAGED",len(files),record["archive"])


if __name__ == "__main__":
    bundle(sys.argv[1])
