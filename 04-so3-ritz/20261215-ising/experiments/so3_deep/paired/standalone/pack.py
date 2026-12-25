"""Package exactly the nine sample sources plus a local blind front end and guide."""
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import traceback
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
HOME="experiments/so3_deep/paired/"
SRC="so3_deep/paired/"
WORK=ROOT/"scratch/so3_paired"
VERSION="2.2.0"
LABEL="so3-paired-"+VERSION
ZIP=LABEL+".zip"
BASE_SNAPSHOT="0fe712beca3fa8c8e4ec2a7690b0bb9f0f604220d5b06cb9d88049ce123847d2"


def git(*args):
    return subprocess.run(["git","--no-replace-objects",*args],cwd=ROOT,check=True,
                          capture_output=True).stdout


def sha(data):
    return sha256(data).hexdigest()


def snapshot(commit):
    assert re.fullmatch("[0-9a-f]{40}",commit)
    git("merge-base","--is-ancestor",commit,"HEAD")
    def source(path):
        data=git("cat-file","blob",commit+":"+path)
        assert data==(ROOT/path).read_bytes()
        return data
    raw=(WORK/"qc3/manifest.json").read_bytes()
    assert sha(raw)==BASE_SNAPSHOT
    m=json.loads(raw)
    job=m["jobs"]["qca3"]
    assert job["reference"] is False and job["entry"]=="paired_worker"
    assert m["stage"]=="qc3"
    trial=job["files"]
    spec=source(HOME+"plan.json")
    assert sha(spec)==m["git"][HOME+"plan.json"]
    modules=json.loads(spec)["modules"]["sample"]
    assert len(modules)==9
    files={}
    for path in modules:
        name=Path(path).name
        data=source(path)
        assert name not in files and sha(data)==m["git"][path]==trial["experiments/so3_mc/n12/"+name]
        files[name]=data
    for name in ("README.md","run.py"):
        files[name]=source(SRC+name)
    assert len(files)==11 and all("\r" not in b.decode("utf-8") for b in files.values())
    sums="".join(sha(data)+"  "+k+"\n" for k,data in sorted(files.items()))
    files["SHA256SUMS"]=sums.encode("ascii")
    assert all(re.fullmatch(r"[a-zA-Z0-9_]+(?:\.(?:md|cpp|py))?",x) for x in files)
    for name,data in files.items():
        if name.endswith(".py"):
            compile(data,name,"exec",dont_inherit=True)
    return files,sha(source(HOME+"standalone/pack.py"))


def make(files):
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,"x") as dst:
        for name,b in sorted(files.items()):
            info=zipfile.ZipInfo(LABEL+"/"+name)
            info.create_system=3
            info.external_attr=0o100644<<16
            info.compress_type=zipfile.ZIP_STORED
            dst.writestr(info,b)
    return buf.getvalue()


def run(action,ticket):
    assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    assert re.fullmatch("pairedsrc[1-9][0-9]*",ticket)
    folder=WORK/ticket
    stamp=HERE/(ticket+".json")
    dst=folder/ZIP
    if action=="pack":
        assert not folder.exists() and not stamp.exists()
        commit=git("rev-parse","HEAD").decode().strip()
    else:
        assert action=="verify"
        commit=json.loads(stamp.read_bytes())["commit"]
    files,builder=snapshot(commit)
    blob=make(files)
    evidence=dict(version=VERSION,ticket=ticket,commit=commit,archive=ZIP,sha256=sha(blob),
                  builder=builder,sample=BASE_SNAPSHOT,files={k:sha(v) for k,v in files.items()})
    if action=="pack":
        folder.mkdir(mode=0o700)
        with dst.open("xb") as f:
            f.write(blob)
        with stamp.open("x",encoding="ascii",newline="\n") as f:
            f.write(json.dumps(evidence,sort_keys=True,indent=2)+"\n")
    assert json.loads(stamp.read_bytes())==evidence and dst.read_bytes()==blob
    with zipfile.ZipFile(dst) as z:
        assert z.namelist()==[LABEL+"/"+k for k in sorted(files)]
        assert z.testzip() is None and all(z.read(LABEL+"/"+k)==v for k,v in files.items())
    print("PASS",ticket,len(files),len(blob),sha(blob))


if __name__=="__main__":
    try:
        run(*sys.argv[1:])
    except BaseException as exc:
        print("BLOCKED", type(exc).__name__, [f.lineno for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
