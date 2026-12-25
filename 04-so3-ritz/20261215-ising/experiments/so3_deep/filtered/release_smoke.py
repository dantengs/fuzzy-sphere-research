"""Authenticated release of only the 1.0.1 smoke ZIP, after both approvals."""
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[2]
FOLDER="/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/filtered.wchVOUxy/portable3"
REMOTE=r"""
import hashlib,json,os,sys
from pathlib import Path
import sysconfig
sys.path += ["/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages",
             sysconfig.get_path("purelib"),sysconfig.get_path("platlib")]
import cryptography
assert cryptography.__version__=="36.0.1"
from cryptography.fernet import Fernet

assert os.getcwd()==folder and Path.cwd().resolve()==Path(folder)
assert (Path.cwd().stat().st_mode&0o077)==0
for p in ("trial.bin","trial.key"):
    assert Path(p).stat().st_mode&0o777==0o400 and not Path(p).is_symlink()
def digest(b): return hashlib.sha256(b).hexdigest()
info=Path("status.json").read_bytes()
assert digest(info)==status
doc=json.loads(info)
assert doc["job"]==job==Path("started.id").read_text().strip()
data=Path("trial.bin").read_bytes()
assert digest(data)==doc["sealed"]
raw=Fernet(Path("trial.key").read_bytes()).decrypt(data)
assert digest(raw)==doc["zip_sha256"]
sys.stdout.buffer.write(raw)
"""


def release(trial_digest):
    assert __debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode
    def committed(rel):
        p=BASE/rel
        b=p.read_bytes()
        assert b==subprocess.run(["git","--no-replace-objects","cat-file","blob",
                                  "HEAD:"+p.relative_to(ROOT).as_posix()],
                                  cwd=ROOT,capture_output=True,check=True).stdout
        return b
    receipt=committed("portable3.json")
    entry=json.loads(receipt)
    data=entry["status"]
    assert data["trial"]==trial_digest and data["archive"]==json.loads(committed("release3.json"))["archive"]
    assert entry["launch"]==json.loads(committed("portable3_job.json"))
    assert entry["launch"]["root"]==FOLDER and data["job"]==entry["launch"]["job"]
    note=committed("reviews/portable3.md")
    assert json.loads(committed("reviews/portable3.json"))==dict(
        approved=True,review=sha256(note).hexdigest(),receipt=sha256(receipt).hexdigest())
    check=json.loads(committed("filtered1.json"))
    assert check["ticket"]=="filtered1" and check["sha256"]==sha256(
        (ROOT/"scratch/so3_filtered/filtered1/Filtered-results.zip").read_bytes()).hexdigest()
    committed("reviews/verified-filtered1.md")
    sealed=ROOT/"scratch/so3_filtered/portable3/trial.bin"
    assert sha256(sealed.read_bytes()).hexdigest()==data["sealed"]
    assert entry["digest"]==sha256((json.dumps(data,sort_keys=True,
           separators=(",",":"),allow_nan=False)+"\n").encode()).hexdigest()
    args=dict(status=entry["digest"],job=data["job"],folder=FOLDER)
    command="set -eu; cd "+FOLDER+"; umask 077; ulimit -c 0; ulimit -v 1048576; "+\
            "timeout 30s nice -n 19 /usr/bin/python3 -I -B -S -"
    code="".join(k+"="+repr(v)+"\n" for k,v in args.items())+REMOTE
    raw=subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=15","ResearchCluster",command],
                       cwd=ROOT,capture_output=True,input=code.encode(),timeout=60,check=True).stdout
    assert sha256(raw).hexdigest()==data["zip_sha256"]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.namelist()==["depths.csv","trial.json"] and z.testzip() is None
        assert sha256(z.read("depths.csv")).hexdigest()==data["table"]
        body=json.loads(z.read("trial.json"))
        assert sha256(json.dumps(body,sort_keys=True,separators=(",",":"),
                                 allow_nan=False).encode()).hexdigest()==trial_digest
    return raw
