"""Hash large sealed members incrementally. Decrypt and validate only on Slurm."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile

from blind import require
import dispatch as d


def checksum(stream):
    h=sha256()
    for part in iter(lambda:stream.read(1024*1024),b""):
        h.update(part)
    return h.hexdigest()


def check_tar(path,record,manifest):
    with tarfile.open(path,"r:") as ar:
        jobs=record["jobs"]
        need={"manifest.json","submitted.ids","tested.json"}
        require(set(jobs)==set(manifest["jobs"]))
        for label in jobs:
            need.update("scratch/so3_blind/"+label+"/"+k for k in
                        ("freeze.json","receipt.json","sealed.bin","VERIFIED"))
        members=ar.getmembers()
        require(len(members)==len(need) and set(ar.getnames())==need)
        for m in members:
            limit=2_000_000_000 if m.name.endswith("/sealed.bin") else 2_000_000
            require(m.isfile() and 0<m.size<limit)

        def read(name):
            with ar.extractfile(name) as h:
                return h.read()

        require(d.sha(read("manifest.json"))==record["manifest"] and
                json.loads(read("manifest.json"))==manifest)
        require(json.loads(read("tested.json"))=={k:v["freeze"] for k,v in jobs.items()})
        require(sorted(row.split() for row in read("submitted.ids").decode("ascii").splitlines())
                ==sorted([k,str(v["id"])] for k,v in jobs.items()))
        for label,job in jobs.items():
            base="scratch/so3_blind/"+label+"/"
            frozen=read(base+"freeze.json")
            rec=read(base+"receipt.json")
            require(d.sha(frozen)==job["freeze"] and d.sha(rec)==job["receipt"])
            require(read(base+"VERIFIED")==job["receipt"].encode()+b"\n")
            with ar.extractfile(base+"sealed.bin") as h:
                require(json.loads(rec)==dict(status="SEALED",freeze=job["freeze"],artifact=checksum(h)))
            lock=json.loads(frozen)
            require(lock["label"]==label and lock["job"]==manifest["jobs"][label])
            require(lock["commit"]==record["commit"] and lock["manifest"]==record["manifest"])
            for k in ("packages","python"):
                require(record.setdefault(k,lock[k])==lock[k])
    with path.open("rb") as h:
        require(checksum(h)==record["archive"])


def command(path):
    require(path.startswith(d.PARENT+"/") and re.fullmatch("[a-z][a-z_0-9]*",path[len(d.PARENT)+1:]))
    # Submit the heavy reader with the same memory-aware scheduler as the solver.
    return ("set -eu; cd "+path+"; umask 077; ulimit -c 0; "
            "srun --partition=normal --job-name=so3_xcheck --nodes=1 --ntasks=1 "
            "--cpus-per-task=1 --time=15 --mem=16G --kill-on-bad-exit=1 "
            "/usr/bin/python3 -I -B -S -")


ARCHIVE=r"""
import hashlib,json,os,re,subprocess,sys,tarfile
from pathlib import Path
assert sys.flags.isolated and sys.flags.dont_write_bytecode and sys.flags.no_site and __debug__
assert Path.cwd()==Path(dest) and Path.cwd().stat().st_mode&0o077==0
assert os.environ["SLURM_CPUS_PER_TASK"]=="1"
names=["manifest.json","submitted.ids","tested.json"]
receipts={}
for k,v in sorted(jobs.items()):
    assert re.fullmatch("[a-z][a-z0-9_]{0,30}",k)
    base="scratch/so3_blind/"+k+"/"
    names.extend(base+p for p in ("freeze.json","receipt.json","sealed.bin","VERIFIED"))
    h=hashlib.sha256(Path(base+"receipt.json").read_bytes()).hexdigest()
    receipts[k]=h
    out=subprocess.run(["/usr/bin/python3","-I","-B","-S","experiments/so3_mc/n12/engine.py",
                        "verify",manifest,k,h,str(v["id"]),v["node"]],
                       capture_output=True,check=True,timeout=360)
    assert out.stdout.strip()==b"VERIFIED "+k.encode()
arc=Path("sealed.tar")
if not arc.exists():
    tmp=arc.with_suffix("."+os.environ["SLURM_JOB_ID"]+".part")
    with tarfile.open(tmp,"x") as t:
        for name in names:
            assert Path(name).is_file() and not Path(name).is_symlink()
            t.add(name,arcname=name,recursive=False)
    os.link(tmp,arc)
    tmp.unlink()
assert arc.is_file() and not arc.is_symlink()
h=hashlib.sha256()
with arc.open("rb") as g:
    for part in iter(lambda:g.read(1048576),b""):
        h.update(part)
print(json.dumps(dict(archive=h.hexdigest(),receipts=receipts,verifier=os.environ["SLURM_JOB_ID"])))
"""


def collect(folder,remote,spec,manifest):
    jobs=d.poll(folder,remote,spec)
    pins=d.read(folder/"pins.json")
    require(set(jobs)==set(pins)==set(manifest["jobs"]))
    require(all(v["state"]=="COMPLETED" and v["exit_code"]=="0:0" and
                v["partition"]=="normal" and v["cpus_per_task"]=="1" for v in jobs.values()))
    dest=d.PARENT+"/"+folder.name
    args=dict(dest=dest,manifest=spec["manifest"],jobs=jobs)
    launch="".join(k+"="+repr(v)+"\n" for k,v in args.items())+ARCHIVE
    const=folder/"archive_check.json"
    if not const.exists():
        q=subprocess.run(["ssh",*d.SSH,d.TARGET,command(dest)],cwd=d.ROOT,input=launch.encode(),
                         capture_output=True,check=True)
        info=json.loads(q.stdout)
        require(set(info)=={"archive","receipts","verifier"} and info["verifier"].isdigit())
        d.write(const,info)
    info=d.read(const)
    receipts=info["receipts"]
    require(set(receipts)==set(jobs) and all(re.fullmatch(d.HEX,h) for h in receipts.values()))
    require(re.fullmatch(d.HEX,info["archive"]))
    receipt_file=folder/"receipts.json"
    if not receipt_file.exists():
        d.write(receipt_file,receipts)
    require(receipts==d.read(receipt_file))
    for k,h in receipts.items():
        jobs[k].update(freeze=pins[k],receipt=h)
    local=folder/"sealed.tar"
    if not local.exists():
        temp=folder/"sealed.transfer"
        if temp.is_file():
            with temp.open("rb") as h:
                if checksum(h)!=info["archive"]:
                    import uuid
                    temp.rename(folder/("partial-"+uuid.uuid4().hex))
        if not temp.exists():
            d.run(["scp",*d.SSH,d.TARGET+":"+dest+"/sealed.tar",str(temp)])
        with temp.open("rb") as h:
            require(checksum(h)==info["archive"])
        temp.rename(local)
    record=dict(spec,jobs=jobs,timezone="Asia/Shanghai",cluster=d.TARGET,directory=dest,
                archive=info["archive"],verifier=info["verifier"])
    check_tar(local,record,manifest)
    (d.HERE/"records").mkdir(exist_ok=True)
    d.write(d.HERE/"records"/(folder.name+".json"),record)
    print("VERIFIED",len(jobs),"SLURM",info["verifier"],"CIPHERTEXT",info["archive"])
