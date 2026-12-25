"""Read-only failure inventory. Do not inspect or unpack any physical results."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

assert __debug__ and sys.flags.no_site and sys.flags.isolated and sys.flags.dont_write_bytecode
BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[2]
FOLDER="/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/filtered.wchVOUxy/portable2"
launch=json.loads((BASE/"portable2_job.json").read_bytes())
assert launch["job"]=="30115" and launch["root"]==FOLDER
code=r"""
from pathlib import Path
import hashlib,json,sys,sysconfig,subprocess
assert str(Path.cwd().resolve())==folder and Path.cwd().stat().st_mode&0o077==0
def sha(b):return hashlib.sha256(b).hexdigest()
data=subprocess.check_output(["scontrol","show","job","-o",launch["job"]]).decode().split()
fields=dict(v.split("=",1) for v in data if "=" in v)
s={k:fields[k] for k in ("JobId","JobName","JobState","NodeList","ExitCode","RunTime","WorkDir","CPUs/Task")}
assert s["JobState"]=="FAILED" and s["NodeList"]==launch["node"] and s["ExitCode"]=="1:0"
assert s["JobId"]==launch["job"]==Path("started.id").read_text().strip()
assert s["WorkDir"]==folder and s["JobName"]=="so3_trialcheck"
for k,h in launch["pins"].items():
    assert sha(Path(k).read_bytes())==h
assert Path("failure.txt").read_bytes()==b"ModuleNotFoundError 31\n"
private,=Path.cwd().glob(".private-*")
assert not private.is_symlink() and private.is_dir() and private.stat().st_mode&0o077==0
assert (private/"QUARANTINED").is_file()
root=private/"so3-symmetry-check-1.0.1"
assert {p.name for p in root.iterdir()}==set(release["files"])|{"out.zip","SHA256SUMS"}
for key,h in release["files"].items():
    assert not (root/key).is_symlink() and sha((root/key).read_bytes())==h
assert not (root/"out.zip").is_symlink()
assert sha((root/"SHA256SUMS").read_bytes())==release["metadata"]
sys.path.append("/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages")
try:
    from cryptography.fernet import Fernet
except ModuleNotFoundError as exc:
    assert exc.name=="cryptography"
else:
    raise AssertionError("mismatch")
sys.path += [sysconfig.get_path("purelib"),sysconfig.get_path("platlib")]
import cryptography
from cryptography.fernet import Fernet
f=Fernet(Fernet.generate_key())
assert f.decrypt(f.encrypt(b"synthetic"))==b"synthetic" and cryptography.__version__=="36.0.1"
assert not any(Path(k).exists() for k in ("trial.key","trial.bin","status.json"))
report=dict(job=s,reason="ModuleNotFoundError cryptography",line=31,raw_preserved=True,
            digest=sha((root/"out.zip").read_bytes()),log=sha(Path("failure.txt").read_bytes()),
            isolated=True,synthetic=True,system_module=cryptography.__file__,version=cryptography.__version__)
print(json.dumps(report,sort_keys=True))
"""
assert hashlib.sha256((BASE/"smoke_trial.py").read_bytes()).hexdigest()==launch["pins"]["smoke_trial.py"]
data=dict(launch=launch,folder=FOLDER,release=json.loads((BASE/"release3.json").read_bytes()))
source="".join(k+"="+repr(v)+"\n" for k,v in data.items())+code
cmd="set -eu; cd "+FOLDER+"; ulimit -c 0; timeout 30s nice -n 19 /usr/bin/python3 -B -I -S -"
r=subprocess.run(["ssh","-o","BatchMode=yes","ResearchCluster",cmd],cwd=ROOT,input=source.encode(),
                 capture_output=True,check=True,timeout=45)
report=json.loads(r.stdout)
report.update(collector=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              job_receipt=hashlib.sha256((BASE/"portable2_job.json").read_bytes()).hexdigest())
with (BASE/"portable2_failed.json").open("xb") as f:
    f.write((json.dumps(report,indent=2,sort_keys=True)+"\n").encode())
print("RETAINED",launch["job"],"SYNTHETIC PASS",report["version"])
