"""Build the paired pattern ABI library twice on the cluster head, never run solvers there."""
import base64
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
    raise RuntimeError("run python -I -B -S without optimization")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/paired.p5diqt0w"
PREFIX = "experiments/so3_deep/paired/"
SOURCES = ("so3_deep/capped/orbit.cpp","so3_deep/paired/paired.cpp")
FLAGS = ["-std=c++17","-O3","-Wall","-Wextra","-Werror","-mpopcnt","-ffp-contract=off","-fno-fast-math",
         "-fPIC","-shared","-Wl,-z,now"]

BUILD = r"""
import base64,hashlib,json,os,platform,subprocess,sys
from pathlib import Path
if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
    raise RuntimeError("run python -I -B -S without optimization")
root = Path.cwd()
assert root==Path(parent) and root.resolve()==root and platform.machine()=="x86_64"
dest = root/ticket
dest.mkdir(mode=0o700)
assert dest.stat().st_mode & 0o077 == 0
tool = Path("/usr/bin/g++")
env = dict(PATH="/usr/bin:/bin",LANG="C",LC_ALL="C",TMPDIR=str(dest),SOURCE_DATE_EPOCH="0")
def sha(raw):
    return hashlib.sha256(raw).hexdigest()
def run(args,wd):
    res = subprocess.run(args,cwd=wd,env=env,capture_output=True,timeout=45,check=True)
    assert not res.stderr
    return res.stdout
identity = dict(compiler=sha(tool.read_bytes()),flags=flags,
                version=run([tool,"-dumpfullversion"],dest).decode().strip(),
                target=run([tool,"-dumpmachine"],dest).decode().strip())
images = {}
for name in ("first","second"):
    cwd = dest/name
    cwd.mkdir(mode=0o700)
    for path,b64 in files.items():
        path = Path(path)
        assert path.name in ("orbit.cpp","paired.cpp")
        src = cwd/path.name
        data = base64.b64decode(b64,validate=True)
        assert sha(data)==pins[path.as_posix()]
        with src.open("xb") as stream:
            stream.write(data)
        src.chmod(0o400)
    for unit in ("paired",):
        target = unit+".so"
        assert not run([tool,*flags,unit+".cpp","-o",target],cwd)
        data = (cwd/target).read_bytes()
        assert len(data)<1024**2 and data.startswith(b"\x7fELF")
        symbols = run(["/usr/bin/nm","-D","--defined-only",target],cwd).decode()
        for api in ["paired_init","paired_close","paired_profile","paired_collect"]:
            assert any(x.endswith(" T "+api) for x in symbols.splitlines())
        if name=="first":
            images[target]=data
        else:
            assert images[target]==data
    for path in files:
        assert sha((cwd/Path(path).name).read_bytes())==pins[path]
print(json.dumps(dict(identity=identity,images={k:base64.b64encode(b).decode()
                                                for k,b in images.items()})))
"""


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def git(*args):
    return subprocess.run(["git",*args],cwd=ROOT,capture_output=True,check=True).stdout


def main(ticket):
    assert re.fullmatch("native[1-9][0-9]*",ticket)
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    commit = git("rev-parse","HEAD").decode().strip()
    dest = ROOT/"scratch/so3_paired"/ticket
    receipt = HERE/(ticket+".json")
    assert not dest.exists() and not receipt.exists()
    def raw(name):
        data = git("cat-file","blob",commit+":"+name)
        assert data==(ROOT/name).read_bytes()
        return data
    files = {s:base64.b64encode(raw(s)).decode() for s in SOURCES}
    pins = {s:sha(raw(s)) for s in SOURCES}
    helper = sha(raw(PREFIX+"build.py"))
    args = dict(parent=PARENT,ticket=ticket,flags=FLAGS,files=files,pins=pins)
    source = "".join(k+"="+repr(v)+"\n" for k,v in args.items())+BUILD
    cmd = ("set -eu; umask 077; cd "+PARENT+"; ulimit -c 0; ulimit -v 1572864; "
           "ulimit -t 100; timeout 120s nice -n 19 /usr/bin/python3 -I -B -S -")
    r = subprocess.run(["ssh","-o","BatchMode=yes","ResearchCluster",cmd],input=source.encode(),
                       cwd=ROOT,capture_output=True,timeout=140)
    if r.returncode:
        print("BUILD FAILED",r.returncode,sha(r.stderr))
        sys.exit(1)
    result=json.loads(r.stdout)
    info = result["identity"]
    assert set(result["images"])=={"paired.so"}
    assert info["flags"]==FLAGS and info["target"].startswith("x86_64")
    assert re.fullmatch("[a-f0-9]{64}",info["compiler"])
    dest.mkdir(exist_ok=False,parents=True)
    artifacts = {}
    for name,enc in result["images"].items():
        data=base64.b64decode(enc,validate=True)
        assert data.startswith(b"\x7fELF") and 0<len(data)<1024**2
        with (dest/name).open("xb") as target:
            target.write(data)
        assert (dest/name).read_bytes()==data
        artifacts[name]=sha(data)
    record = dict(schema="so3-native/1",ticket=ticket,commit=commit,builder=helper,inputs=pins,
                  compiler=info,images=artifacts,remote=PARENT+"/"+ticket,identical_builds=2)
    with receipt.open("x",encoding="ascii",newline="\n") as out:
        out.write(json.dumps(record,sort_keys=True,indent=2)+"\n")
    print("BUILT",ticket,info["version"],sha(receipt.read_bytes()))


if __name__=="__main__":
    try:
        main(sys.argv[1])
    except Exception as e:
        print("BUILD BLOCKED",type(e).__name__)
        sys.exit(1)
