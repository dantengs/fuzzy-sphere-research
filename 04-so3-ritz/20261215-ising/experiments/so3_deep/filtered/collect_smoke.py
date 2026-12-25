"""Read the technical receipt and encrypted output. Never fetch the key."""
import sys
assert __debug__ and sys.flags.dont_write_bytecode and sys.flags.isolated and sys.flags.no_site
import hashlib,json,subprocess,pathlib,re
p=pathlib.Path("experiments/so3_deep/filtered/")
a=json.loads((p/"portable3_job.json").read_bytes())
assert set(a["pins"])=={"so3-symmetry-check-1.0.1.zip","smoke_trial.py","smoke_trial.sh"}
assert all(re.fullmatch("[0-9a-f]{64}",h) for h in a["pins"].values())
id0=a["job"]
folder=a["root"]
assert folder=="/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/filtered.wchVOUxy/portable3" and id0.isdigit()
def get(cmd):
    return subprocess.run(["ssh","-o","BatchMode=yes","ResearchCluster",cmd],capture_output=True,check=True,timeout=30).stdout
row=get("scontrol show job -o "+id0).decode()
values={x.split("=",1)[0]:x.split("=",1)[1] for x in row.split() if "=" in x}
assert values["JobId"]==id0 and values["JobName"]=="so3_trialcheck" and values["WorkDir"]==folder
info={k:values[k] for k in ("JobState","RunTime","ExitCode","NodeList","Partition","NumCPUs","CPUs/Task","NumTasks","ReqTRES","AllocTRES","NumNodes")}
print(info)
if info["JobState"]=="COMPLETED":
    assert info["ExitCode"]=="0:0" and info["NodeList"]==a["node"] and info["Partition"]=="normal" and info["NumTasks"]==info["CPUs/Task"]==info["NumNodes"]=="1"
    assert info["ReqTRES"]=="cpu=1,mem=1G,node=1,billing=1"
    assert re.fullmatch("epyc[0-9a-z]+-[0-9]+-[0-9]+",a["node"])
    node=get("scontrol show node -o "+a["node"]).decode().split()
    info["ThreadsPerCore"],=[x.split("=")[1] for x in node if x.startswith("ThreadsPerCore=")]
    assert info["NumCPUs"]==info["ThreadsPerCore"]=="2" and info["AllocTRES"]=="cpu=2,mem=1G,node=1,billing=2"
    names=get("set -eu; cd "+folder+"; ls -A1").decode().splitlines()
    assert sorted(names)==sorted([*a["pins"],"started.id","status.json","trial.key","trial.bin"])
    assert get("cd "+folder+"; cat started.id").decode().strip()==id0
    checks=get("set -eu; cd "+folder+"; sha256sum smoke_trial.py smoke_trial.sh so3-symmetry-check-1.0.1.zip").decode()
    assert {z.split()[1]:z.split()[0] for z in checks.splitlines()}==a["pins"]
    raw=get("cd "+folder+"; cat status.json")
    d=json.loads(raw)
    assert d["job"]==id0 and d["node"].split(".")[0]==a["node"]
    assert d["sizes"]==[3,4] and d["rows"]==20 and d["no_overwrite"] is True
    assert d["archive"]==a["pins"]["so3-symmetry-check-1.0.1.zip"] and d["source"]==a["pins"]["smoke_trial.py"]
    assert all(re.fullmatch("[0-9a-f]{64}",d[k]) for k in ("zip_sha256","table","trial","sealed"))
    assert set(d)==set("job node archive zip_sha256 sealed table source trial sizes rows no_overwrite".split())
    stats=get("cd "+folder+"; stat -c '%a' trial.bin trial.key")
    assert stats.split()==[b"400",b"400"]
    sealed=get("cd "+folder+"; cat trial.bin")
    assert hashlib.sha256(sealed).hexdigest()==d["sealed"]
    out=pathlib.Path("scratch/so3_filtered/portable3")
    out.mkdir(exist_ok=False)
    with (out/"trial.bin").open("xb") as h:h.write(sealed)
    report=dict(launch=a,slurm=info,status=d,digest=hashlib.sha256(raw).hexdigest())
    with (p/"portable3.json").open("xb") as h:h.write((json.dumps(report,sort_keys=True,indent=2)+"\n").encode())
    print("SMOKE OK",id0,report["digest"])
