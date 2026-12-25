"""Slurm smoke of the published application, isolated from all other jobs."""
import base64
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re
import subprocess
import sys
import time
import zipfile

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode and sys.flags.no_site):
    raise RuntimeError("requires unoptimized python -I -B -S")

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRATCH = ROOT/"scratch/so3_capped"
PACKAGE = "so3-capped-2.1.0.zip"
PARENT = "/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/capped.YN9dvKdu"
SSH = ["ssh","-o","BatchMode=yes","-o","ConnectTimeout=15","ResearchCluster"]


def sha(data):
    return sha256(data).hexdigest()


def commit(path):
    data=path.read_bytes()
    assert data==subprocess.check_output(["git","--no-replace-objects","cat-file","blob",
                        "HEAD:"+path.relative_to(ROOT).as_posix()],cwd=ROOT)
    return data


def record(path,value):
    with path.open("xb") as h:
        h.write((json.dumps(value,sort_keys=True,indent=2,allow_nan=False)+"\n").encode())


def remote(command,source=None):
    return subprocess.run([*SSH,command],cwd=ROOT,input=source,capture_output=True,check=True).stdout


def environment():
    archive=(SCRATCH/"release1"/PACKAGE).read_bytes()
    package=json.loads(commit(HERE/"release1.json"))
    build=json.loads(commit(HERE/"native3.json"))
    assert build["ticket"]=="native3" and build["remote"]==PARENT+"/native3"
    assert package["version"]=="2.1.0" and package["archive"]==sha(archive)
    assert build["inputs"]=={"so3_deep/capped/orbit.cpp":package["files"]["orbit.cpp"]}
    for key,value in package["files"].items():
        assert sha(commit(ROOT/"so3_deep/capped"/key))==value
    return {PACKAGE:archive,"smoke.py":commit(HERE/"smoke.py"),"smoke.sh":commit(HERE/"smoke.sh")},build["images"]["orbit.so"]


LAUNCH=r"""
import base64,hashlib,json,os,re,subprocess
from pathlib import Path
here=Path.cwd()
assert here==Path(parent) and here.resolve()==here and here.stat().st_mode&0o077==0
folder=here/ticket
folder.mkdir(mode=0o700)
os.chdir(folder)
assert Path.cwd().resolve()==folder
for name in [package,"smoke.py","smoke.sh","orbit.so"]:
    raw=((here/"native3/first/orbit.so").read_bytes() if name=="orbit.so" else
         base64.b64decode(transfer[name],validate=True))
    assert hashlib.sha256(raw).hexdigest()==pins[name]
    with Path(name).open("xb") as h:
        h.write(raw)
    Path(name).chmod(0o400)
args=["--job-name=so3_capcli","smoke.sh",pins["smoke.py"],pins[package],pins["orbit.so"]]
subprocess.run(["sbatch","--test-only",*args],capture_output=True,check=True)
job=subprocess.check_output(["sbatch","--parsable",*args]).decode().strip()
assert re.fullmatch(r"\d+",job)
with Path("submitted.id").open("x") as h:
    h.write(job+"\n")
print(job)
"""


def submit(ticket):
    assert not (HERE/(ticket+"_job.json")).exists()
    commit(HERE/"reviews/release1.md")
    files,library=environment()
    pins={**{k:sha(v) for k,v in files.items()},"orbit.so":library}
    values=dict(parent=PARENT,ticket=ticket,package=PACKAGE,pins=pins,
                transfer={k:base64.b64encode(v).decode() for k,v in files.items()})
    py="".join(k+"="+repr(v)+"\n" for k,v in values.items())+LAUNCH
    job=remote("set -eu; umask 077; cd "+PARENT+"; /usr/bin/python3 -I -B -S -",py.encode()).decode().strip()
    assert job.isdigit()
    rec=dict(root=PARENT+"/"+ticket,job=job,pins=pins,launcher=sha(commit(HERE/"portable.py")))
    record(HERE/(ticket+"_job.json"),rec)
    print("SLURM",job,ticket,flush=True)


def collect(ticket):
    receipt=json.loads((HERE/(ticket+"_job.json")).read_bytes())
    files,library=environment()
    pins={**{k:sha(v) for k,v in files.items()},"orbit.so":library}
    folder=PARENT+"/"+ticket
    assert receipt["root"]==folder and receipt["pins"]==pins
    job=receipt["job"]
    assert job.isdigit()
    last=None
    while True:
        raw=remote("scontrol show job -o "+job).decode()
        info=dict(x.split("=",1) for x in raw.split() if "=" in x)
        assert info["JobId"]==job and info["JobName"]=="so3_capcli" and info["WorkDir"]==folder
        state=info["JobState"]
        if state!=last:
            print("CLI",job,state,flush=True)
            last=state
        if state not in ("PENDING","CONFIGURING","RUNNING","COMPLETING"):
            break
        time.sleep(8)
    assert state=="COMPLETED" and info["ExitCode"]=="0:0"
    assert info["Partition"]=="normal" and info["NumNodes"]==info["NumTasks"]==info["CPUs/Task"]=="1"
    assert "mem=2G" in info["ReqTRES"].split(",") and "cpu=1" in info["ReqTRES"].split(",")
    ctx="set -eu; cd "+folder+"; "
    expected=sorted([*pins,"submitted.id","started.id","status.json","trial.bin","trial.key"])
    assert sorted(remote(ctx+"ls -A1").decode().splitlines())==expected
    assert remote(ctx+"cat submitted.id started.id").decode().split()==[job]*2
    assert remote(ctx+"stat -c '%a' trial.bin trial.key").decode().split()==["400","400"]
    checks=remote(ctx+"sha256sum "+" ".join(sorted(pins))).decode().splitlines()
    assert {row.split()[1]:row.split()[0] for row in checks}==pins
    raw=remote(ctx+"cat status.json")
    status=json.loads(raw)
    assert set(status)==set("job node archive zip_sha256 sealed table source trial library sizes rows no_overwrite pin_rejected".split())
    assert status["job"]==job and status["node"].split(".")[0]==info["NodeList"]
    assert status["sizes"]==[3,4,5] and status["rows"]==72
    assert status["pin_rejected"] is status["no_overwrite"] is True
    for name in ("zip_sha256","sealed","table","trial"):
        assert re.fullmatch("[a-f0-9]{64}",status[name])
    assert (status["archive"],status["library"],status["source"])==(pins[PACKAGE],library,pins["smoke.py"])
    blob=remote(ctx+"cat trial.bin")
    assert sha(blob)==status["sealed"]
    dest=SCRATCH/ticket
    dest.mkdir(exist_ok=False)
    with (dest/"trial.bin").open("xb") as h:
        h.write(blob)
    keys="JobId JobName JobState NodeList WorkDir Partition NumCPUs NumNodes NumTasks CPUs/Task RunTime ReqTRES AllocTRES ExitCode".split()
    rec=dict(launch=receipt,slurm={k:info[k] for k in keys},status=status,digest=sha(raw))
    record(HERE/(ticket+".json"),rec)
    print("SEALED",job,rec["digest"])


OPEN=r"""
import hashlib,json,os,sys,sysconfig
from pathlib import Path
sys.path += ["/nfs/work/researcher/venv_dqcp_v2/lib/python3.9/site-packages",
             sysconfig.get_path("purelib"),sysconfig.get_path("platlib")]
import cryptography
assert cryptography.__version__=="36.0.1" and os.environ["SLURM_CPUS_PER_TASK"]=="1"
from cryptography.fernet import Fernet
def digest(raw): return hashlib.sha256(raw).hexdigest()
assert Path.cwd()==Path(folder)==Path.cwd().resolve()
assert Path.cwd().stat().st_mode&0o077==0
for name in ("trial.bin","trial.key"):
    assert not Path(name).is_symlink() and Path(name).stat().st_mode&0o777==0o400
data=Path("status.json").read_bytes()
assert digest(data)==rec["digest"] and json.loads(data)==rec["status"]
assert rec["status"]["job"]==Path("started.id").read_text().strip()
raw=Path("trial.bin").read_bytes()
assert digest(raw)==rec["status"]["sealed"]
result=Fernet(Path("trial.key").read_bytes()).decrypt(raw)
assert digest(result)==rec["status"]["zip_sha256"]
sys.stdout.buffer.write(result)
"""


def release(ticket,label):
    assert re.fullmatch("capped[1-9][0-9]*",label)
    ticket_bytes=commit(HERE/(ticket+".json"))
    audit=commit(HERE/"reviews"/(ticket+".md"))
    assert json.loads(commit(HERE/"reviews"/(ticket+".json")))==dict(
        approved=True,review=sha(audit),receipt=sha(ticket_bytes))
    rec=json.loads(ticket_bytes)
    status=rec["status"]
    folder=PARENT+"/"+ticket
    assert rec["launch"]==json.loads(commit(HERE/(ticket+"_job.json")))
    assert rec["launch"]["root"]==folder and rec["launch"]["job"]==status["job"]
    files,library=environment()
    assert status["archive"]==sha(files[PACKAGE]) and status["library"]==library
    assert sha((SCRATCH/ticket/"trial.bin").read_bytes())==status["sealed"]
    src=json.loads(commit(HERE/(label+".json")))
    note=commit(HERE/"reviews"/("verified-"+label+".md"))
    assert b"PASS archives=4 groups=4 tables=6" in note
    # Authenticate the exact receipt, archive, per-wave reviews and independently
    # reconstructed moments. A note alone cannot grant permission to publish.
    commit(HERE/"verify_release.py")
    proof=subprocess.run([sys.executable,"-I","-B","-S",str(HERE/"verify_release.py"),label],
                         cwd=ROOT,check=True,capture_output=True)
    assert proof.stdout.splitlines()==[b"PASS archives=4 groups=4 tables=6"] and not proof.stderr
    launcher=subprocess.check_output(["git","--no-replace-objects","cat-file","blob",
           "9f3edd43f30c56edcbe586f8ce4cae741a4d13d7:experiments/so3_deep/capped/portable.py"],cwd=ROOT)
    assert rec["launch"]["launcher"]==sha(launcher)
    assert rec["launch"]["pins"]=={**{k:sha(v) for k,v in files.items()},"orbit.so":library}
    assert sha((json.dumps(status,sort_keys=True,allow_nan=False,separators=(",",":"))+"\n").encode())==rec["digest"]
    data=(SCRATCH/label/"Capped-results.zip").read_bytes()
    assert sha(data)==src["sha256"] and src["ticket"]==label
    with zipfile.ZipFile(BytesIO(data)) as z:
        stamps=z.read("sources.json")
        assert sha(stamps)==src["sources"]
        pins=json.loads(stamps)["files"]
        reference={}
        approved={}
        for item in json.loads(stamps)["groups"][:2]:
            path="raw/"+item["raw"]+".json"
            b=z.read(path)
            assert sha(b)==pins[path]
            doc=json.loads(b)
            for row in doc["assessments"]:
                approved[row["n"]]=row["runs"][0]["studies"]
            for key,h in doc["inputs"].items():
                raw=z.read("raw/"+key+".json")
                assert sha(raw)==h
                part=json.loads(raw)
                if part["case"].get("leg")!=0:
                    continue
                for row in part["rows"]:
                    reference[row["n"],row["sector"]]=row
        table=z.read("dimensions.csv")
        assert sha(table)==pins["dimensions.csv"]
        expected=b"".join(table.splitlines(keepends=True)[:73])
        assert len(expected.splitlines())==73
    args="folder="+repr(folder)+"\nrec="+repr(rec)+"\n"+OPEN
    command=("set -eu; cd "+folder+"; umask 077; ulimit -c 0; "
             "srun --partition=normal --job-name=so3_cliread --nodes=1 --ntasks=1 "
             "--cpus-per-task=1 --time=5 --mem=1G /usr/bin/python3 -I -B -S -")
    result=remote(command,args.encode())
    assert sha(result)==status["zip_sha256"]
    with zipfile.ZipFile(BytesIO(result)) as z:
        assert z.namelist()==["dimensions.csv","results.json"] and z.testzip() is None
        t,b=z.read("dimensions.csv"),z.read("results.json")
        assert sha(t)==status["table"] and sha(b)==status["trial"]
        trials=json.loads(b)["records"]
        assert [row["n"] for row in trials]==[3,4,5]
        for r in trials:
            assert r["raw"]==[reference[r["n"],key] for key in "SJT"]
            assert r["studies"]==approved[r["n"]]
        assert t==expected
        package=json.loads(commit(HERE/"release1.json"))
        files_used={k:package["files"][k] for k in ("orbit.cpp","spectrum.py","table.py","run.py")}
        files_used["orbit.so"]=library
        records=[dict(n=n,raw=[reference[n,k] for k in "SJT"],studies=approved[n]) for n in (3,4,5)]
        content=dict(version="2.1.0",sources=files_used,records=records)
        assert b==(json.dumps(content,allow_nan=False,sort_keys=True,separators=(",",":"))+"\n").encode("ascii")
    path=SCRATCH/ticket/"check.zip"
    with path.open("xb") as h:
        h.write(result)
    print("PASS",ticket,"9 SECTORS 72 ESTIMATES",sha(result))


if __name__=="__main__":
    try:
        assert subprocess.check_output(["git","branch","--show-current"],cwd=ROOT).strip()==b"codex/fuzzy-sphere-so3-mc"
        assert Path.cwd().resolve()==ROOT
        commit(Path(__file__).resolve())
        mode,stage,*extra=sys.argv[1:]
        assert re.fullmatch("cli[1-9][0-9]*",stage)
        {"submit":submit,"collect":collect,"release":release}[mode](stage,*extra)
    except BaseException as exc:
        import traceback
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno) for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
