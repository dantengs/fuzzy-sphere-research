"""One small Slurm QA job on the already authenticated, deterministic trial data."""
import base64
from hashlib import sha256
import json
from pathlib import Path
import re
import shlex
import subprocess
import sys
import zlib


if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("run with python -I -B")
HERE=Path(__file__).resolve().parent
CAP=HERE.parent
ROOT=CAP.parents[2]
OUT=ROOT/"scratch/so3_capped"
PARENT="/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/capped.YN9dvKdu"


def sha(x):
    return sha256(x).hexdigest()


def json_bytes(x):
    return (json.dumps(x,sort_keys=True,indent=2,allow_nan=False)+"\n").encode()


def git(*parts):
    return subprocess.check_output(["git","--no-replace-objects",*parts],cwd=ROOT,stderr=subprocess.DEVNULL)


def pin(p):
    path=p.relative_to(ROOT).as_posix()
    raw=git("cat-file","blob","HEAD:"+path)
    assert raw==p.read_bytes()
    return raw


def load_function(p,method):
    ctx={"__file__":str(p),"__name__":"independent_reader"}
    exec(compile(pin(p),str(p),"exec",dont_inherit=True),ctx)
    return ctx[method]


def snapshot():
    assert git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc"
    paths=[HERE/k for k in ["plan.md","project.py","independent.py","cluster.py"]]
    paths.extend(CAP/k for k in ["readback.py","verify_release.py","capped1.json","reviews/verified-capped1.md"])
    pins={p.relative_to(ROOT).as_posix():sha(pin(p)) for p in paths}
    assert b"PASS archives=4 groups=4 tables=6" in pin(paths[-1])
    rec=json.loads(pin(CAP/"capped1.json"))
    assert rec["ticket"]=="capped1" and rec["archive"]=="Capped-results.zip"
    blob=(OUT/"capped1"/rec["archive"]).read_bytes()
    assert sha(blob)==rec["sha256"]
    sides=[]
    for _,records in load_function(CAP/"readback.py","load")(blob):
        projected=[]
        for record in records:
            raw=[]
            for m in record["raw"]:
                own={k:m[k] for k in ("n","leg","sector","G","B")}
                own["tail"]={k:m["tail"][k] for k in "GB"}
                raw.append(own)
            trials=[]
            for t in record["studies"]:
                channels={}
                for k,sequence in t["channels"].items():
                    series=[]
                    for step in sequence:
                        item={p:step[p] for p in ("depth","rank","cut","metric","flags")}
                        item["roots"]=[{k0:r[k0] for k0 in ("energy","coefficients","low")}
                                       for r in step["roots"]]
                        series.append(item)
                    channels[k]=series
                trials.append(dict(channels=channels,cut=t["cut"]))
            projected.append(dict(n=record["n"],raw=raw,studies=trials))
        sides.append(projected)
    payload=zlib.compress(json.dumps(sides,sort_keys=True,separators=(",",":"),allow_nan=False).encode(),9)
    src=pin(HERE/"project.py")
    manifest=dict(schema="so3-retention/1",input_sha256=sha(blob),payload=sha(payload),
                  source=sha(src),pins=pins,remote_parent=PARENT)
    return blob,manifest,src,payload


REMOTE=r"""
import base64,hashlib,json,os,re,subprocess,sys,time
from pathlib import Path
def sha(x):return hashlib.sha256(x).hexdigest()
def encoded(x):return base64.b64encode(x).decode("ascii")
def write(name,raw):
    with open(name,"xb") as f:f.write(raw)
def raw(name):return Path(name).read_bytes()
def status(code):return {x.split("=",1)[0]:x.split("=",1)[1] for x in code.split() if "=" in x}
os.umask(0o077)
spec=json.load(sys.stdin)
ticket=spec["ticket"]
assert re.fullmatch("retention[1-9][0-9]*",ticket)
file=base64.b64decode(spec["manifest"])
m=json.loads(file)
folder=Path.cwd()/ticket
assert str(Path.cwd())==m["remote_parent"] and sha(file)==sys.argv[1]
if spec["mode"]=="run":
    folder.mkdir(exist_ok=False)
    os.chdir(folder)
    write("manifest.json",file)
    for f,k in (("project.py","source"),("trial.z","payload")):
        b=base64.b64decode(spec[k])
        assert sha(b)==m[k]
        write(f,b)
    for k in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS",
              "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"]:
        os.environ[k]="1"
    cmd=["srun","--partition=normal","--job-name=so3_"+ticket,"--cpus-per-task=1","--nodes=1","--ntasks=1",
         "--time=8","--mem=2G","--kill-on-bad-exit=1","/usr/bin/python3","-I","-B","-S","project.py",m["source"],m["payload"]]
    with open("launch.log","xb") as log:
        x=subprocess.run(cmd,stdin=subprocess.DEVNULL,stdout=log,stderr=log)
    write("exit.txt",str(x.returncode).encode())
    assert x.returncode==0
else:
    assert spec["mode"]=="collect" and not folder.is_symlink()
    os.chdir(folder)
assert raw("manifest.json")==file and sha(raw("project.py"))==m["source"] and sha(raw("trial.z"))==m["payload"]
assert raw("exit.txt")==b"0"
r=json.loads(raw("run.json"))
assert re.fullmatch("[1-9][0-9]+",r["job"])
if not Path("slurm.json").exists():
    for i in range(20):
        text=subprocess.check_output(["scontrol","show","job","-o",r["job"]]).decode()
        j=status(text)
        if j["JobState"]=="COMPLETED": break
        time.sleep(1)
    names="JobId JobName WorkDir JobState NodeList Partition CPUs/Task ExitCode StartTime EndTime RunTime".split()
    assert j["JobState"]=="COMPLETED"
    write("slurm.json",json.dumps({k:j[k] for k in names},sort_keys=True).encode())
print(json.dumps({f:encoded(raw(f)) for f in ("run.json","slurm.json","depth.csv")}))
"""


def main(mode,ticket):
    if not re.fullmatch("retention[1-9][0-9]*",ticket) or mode not in ("run","collect","verify"):
        raise ValueError
    blob,manifest,src,payload=snapshot()
    folder=OUT/ticket
    manifest_bytes=json_bytes(manifest)
    source=folder/"manifest.json"
    evidence=HERE/(ticket+".json")
    if mode=="verify":
        trusted=pin(evidence)
    if mode=="run":
        assert not evidence.exists()
        folder.mkdir(exist_ok=False)
        with source.open("xb") as f:
            f.write(manifest_bytes)
    assert source.read_bytes()==manifest_bytes
    files=("run.json","slurm.json","depth.csv")
    if mode!="verify":
        assert not evidence.exists() or pin(evidence)==evidence.read_bytes()
        def encode(b):return base64.b64encode(b).decode("ascii")
        msg=dict(mode=mode,ticket=ticket,manifest=encode(manifest_bytes),source=encode(src),payload=encode(payload))
        cmd="set -eu; umask 077; ulimit -c 0; cd "+PARENT+"; /usr/bin/python3 -I -B -S -c "+shlex.quote(REMOTE)+" "+sha(manifest_bytes)
        p=subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=20","ResearchCluster",cmd],
                         input=json_bytes(msg),capture_output=True)
        if p.returncode:
            print("REMOTE",p.returncode,sha(p.stderr),re.findall(r'line ([0-9]+),',p.stderr.decode(errors="ignore"))[-3:])
            raise RuntimeError
        outputs=json.loads(p.stdout)
        assert set(outputs)==set(files)
        for k in files:
            value=base64.b64decode(outputs[k],validate=True)
            if (folder/k).exists():
                assert (folder/k).read_bytes()==value
            else:
                with (folder/k).open("xb") as f:
                    f.write(value)
    info,job=(json.loads((folder/k).read_bytes()) for k in files[:2])
    table=(folder/"depth.csv").read_bytes()
    assert job["JobState"]=="COMPLETED" and job["ExitCode"]=="0:0" and job["Partition"]=="normal"
    assert info["job"]==job["JobId"] and job["JobName"]=="so3_"+ticket and job["CPUs/Task"]=="1"
    assert job["WorkDir"]==PARENT+"/"+ticket and info["host"].split(".")[0]==job["NodeList"]
    assert info["cpu"]>0 and 0<info["peak_kib"]<=2*1024**2
    assert info["python"]=="3.9.25" and info["numpy"]=="2.0.2" and info["nmant"]==63
    assert set(info["threads"])=={1}
    assert info["source"]==sha(src) and info["payload"]==sha(payload)
    assert info["table"]==sha(table) and info["rows"]==1680
    stats=load_function(HERE/"independent.py","verify")(blob,table)
    assert set(stats)==set("rows paired flagged missing".split()) and stats["rows"]==1680
    assert stats["paired"]+stats["missing"]==1680
    assert snapshot()[1]==manifest
    rec=json_bytes(dict(manifest=manifest,ticket=ticket,run=info,job=job,stats=stats,
                        files={k:sha((folder/k).read_bytes()) for k in files}))
    if mode=="verify":
        assert rec==trusted==pin(evidence)
    elif evidence.exists():
        assert pin(evidence)==rec
    else:
        assert mode in ("run","collect") and p.returncode==0
        with evidence.open("xb") as f:f.write(rec)
    print("PASS",ticket,job["JobId"],stats["rows"],sha(rec))


if __name__=="__main__":
    try:
        main(*sys.argv[1:])
    except BaseException as e:
        import traceback
        print("BLOCKED",type(e).__name__,[(Path(t.filename).name,t.lineno) for t in traceback.extract_tb(e.__traceback__)])
        sys.exit(1)
