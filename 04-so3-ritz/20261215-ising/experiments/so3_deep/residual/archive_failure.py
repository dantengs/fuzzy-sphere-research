"""Preserve the exact rs2 artifacts and closed compiler failure without disclosure."""
import base64
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import io
import tarfile

assert __debug__ and sys.flags.isolated and sys.dont_write_bytecode
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WORK = ROOT/"scratch/so3_residual/rs2"
BASE = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/residual.SZOn8KVo/rs2"

CHECK = r"""
import base64,hashlib,json,sys,io,zipfile
from pathlib import Path
from hashlib import sha256
def sha(raw): return sha256(raw).hexdigest()
base = Path.cwd()
assert sha((base/"manifest.json").read_bytes())==spec["manifest"]
sys.path.insert(0,str(base/"experiments/so3_mc/n12"))
import engine
from cryptography.fernet import Fernet
doc = engine.meta(spec["manifest"])
data, summary = {},{}
for k in spec["jobs"]:
    home=engine.STORE/k
    lock=engine.freeze(doc,spec["manifest"],k)
    assert (home/"freeze.json").read_bytes()==lock and sha(lock)==pins[k]
    assert not (home/"EXPOSED").exists()
    for filename in ("freeze.json","receipt.json","sealed.bin"):
        content=(home/filename).read_bytes()
        data[k+"/"+filename]=base64.b64encode(content).decode()
    seal=(home/"sealed.bin").read_bytes()
    h=sha((home/"receipt.json").read_bytes())
    state=engine.blind.verify(home,h)
    job=doc["jobs"][k]
    rec=jobs[k]
    info=dict(receipt=h,freeze=pins[k],ciphertext=sha(seal),status=state)
    if k=="rse":
        assert rec["state"]=="COMPLETED" and state=="SEALED"
        plain=engine.payload(home,h,pins[k])
        with zipfile.ZipFile(io.BytesIO(plain)) as z:
            engine.validate_outputs(z,job["expect"],str(rec["id"]),rec["node"],pins[k],
                                    sha(engine.task_bytes(k,job)))
            assert not z.read("worker.log")
            info["output"]=sha(z.read("data/result.json"))
    else:
        assert rec["state"]=="FAILED" and state=="FAILED_SEALED"
        assert (home/"QUARANTINED").exists()
        head,plain=Fernet(engine.blind.key_file(home).read_bytes()).decrypt(seal).split(b"\n",1)
        assert json.loads(head)==[pins[k],state]
        with zipfile.ZipFile(io.BytesIO(plain)) as z:
            rt=json.loads(z.read("runtime.json"))
            assert str(rec["id"])==rt["job"] and rt["returncode"]!=0
            log=z.read("worker.log")
            assert b"FileNotFoundError: [Errno 2] No such file or directory: '/usr/bin/g++'" in log
            assert not any(p.startswith("data/") for p in z.namelist())
            info.update(log=sha(log),failure="g++ executable missing",partial=False)
    summary[k]=info
print(json.dumps([data,summary]))
"""


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def check():
    def read(name):
        return json.loads((WORK/(name+".json")).read_bytes())
    spec,jobs,pins=map(read,("source","status","pins"))
    assert read("ids")=={"rse":"29903","rsl0n3":"29904","rsl1n3":"29905"}
    assert spec["stage"]=="rs2" and set(jobs)==set(pins)==set(spec["jobs"])
    assert sha((WORK/"input.tar").read_bytes())==spec["source_tar"]
    assert sha((WORK/"manifest.json").read_bytes())==spec["manifest"]
    assert read("manifest")["commit"]==spec["commit"]
    source = "spec="+repr(spec)+"\njobs="+repr(jobs)+"\npins="+repr(pins)+"\n"+CHECK
    cmd = ("set -eu; cd "+BASE+"; ulimit -c 0; ulimit -v 1572864; "
           "timeout 45s nice -n 19 /usr/bin/python3 -I -B -S -")
    r = subprocess.run(["ssh","-o","BatchMode=yes","ResearchCluster",cmd],input=source.encode(),
                       cwd=ROOT,capture_output=True,timeout=60,check=True)
    data,summary=json.loads(r.stdout)
    assert set(data)=={k+"/"+n for k in pins for n in ("freeze.json","receipt.json","sealed.bin")}
    b=io.BytesIO()
    with tarfile.open(fileobj=b,mode="w") as z:
        for name in sorted(data):
            info=tarfile.TarInfo(name)
            raw=base64.b64decode(data[name],validate=True)
            info.mode,info.size=0o600,len(raw)
            z.addfile(info,io.BytesIO(raw))
    archive=WORK/"attempt.tar"
    if not archive.exists():
        archive.write_bytes(b.getvalue())
    assert archive.read_bytes()==b.getvalue()
    out=HERE/"failures/rs2.json"
    out.parent.mkdir(exist_ok=True)
    doc=dict(snapshot=spec,summary=summary,slurm=jobs,archive=sha(b.getvalue()),base=BASE)
    if not out.exists():
        with out.open("x",encoding="ascii",newline="\n") as f:
            f.write(json.dumps(doc,sort_keys=True,indent=2)+"\n")
    assert json.loads(out.read_bytes())==doc
    print("RETAINED rs2 3 JOBS",doc["archive"])


if __name__=="__main__":
    try:
        check()
    except BaseException as exc:
        tb=exc.__traceback__
        while tb.tb_next:
            tb=tb.tb_next
        print(type(exc).__name__,tb.tb_lineno)
        sys.exit(1)
