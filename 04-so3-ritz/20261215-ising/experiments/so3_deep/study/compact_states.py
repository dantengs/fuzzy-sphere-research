"""Keep approved scalar data and a vector inventory before retiring state checkpoints.

Read only three pre-approved *deterministic* studies. Never read or recover MC
files. No deletion, no changes to a Slurm working directory. A second command
can verify the compact file without access to vectors, SSH or a cluster.
"""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import zipfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
BASE=HERE.parent
RESULT=ROOT/"scratch/so3_deep/core1"
PIN=HERE/"core1.json"
ZA="state-summaries.zip"
STAGES={"control":("cm1","cl1"),"filtered":("fm1","fl1"),"extension":("fx2",)}
HEX=r"[0-9a-f]{64}"
REMOTE=r"""
import json,sys,io,os,zipfile
from hashlib import sha256
from pathlib import Path
def h(b): return sha256(b).hexdigest()
assert __debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode and sys.flags.no_site
assert os.environ["SLURM_CPUS_PER_TASK"]=="1"
base=Path.cwd()
assert base.resolve()==Path(record["directory"]) and base.name==record["stage"]
source=(base/"manifest.json").read_bytes()
assert h(source)==record["manifest"]
doc=json.loads(source)
for p,pin in doc["supervisor"].items():
    assert h((base/p).read_bytes())==pin
sys.path.insert(0,str(base/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(record["manifest"])==doc
def read(name):
    root=base/"scratch"/"so3_blind"/name
    task=doc["jobs"][name]
    rec=record["jobs"][name]
    assert task["expect"]==["result.json","states.npz"] and not task["inputs"]
    assert rec["state"]=="COMPLETED" and rec["exit_code"]=="0:0"
    assert engine.freeze(doc,record["manifest"],name)==(root/"freeze.json").read_bytes()
    data=engine.payload(root,rec["receipt"],rec["freeze"])
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        engine.validate_outputs(z,task["expect"],str(rec["id"]),rec["node"],rec["freeze"],
                                h(engine.task_bytes(name,task)))
        assert not z.read("worker.log")
        rt=z.read("runtime.json")
        value=z.read("data/result.json")
        states=z.read("data/states.npz")
    obj=json.loads(value)
    assert h(value)==proof[name]["sha256"] and h(rt)==proof[name]["runtime"]
    assert obj["label"]==name and obj["vector_hash"]==h(states)
    with zipfile.ZipFile(io.BytesIO(states)) as a:
        names=a.namelist()
        assert len(set(names))==len(names)
        assert all(t.endswith(".npy") and "/" not in t for t in names)
        sizes={t:a.getinfo(t).file_size for t in names}
    return dict(result=value.decode("ascii"),runtime=rt.decode("ascii"),state_bytes=len(states),
                vector_hash=h(states),arrays=sizes)
print(json.dumps(dict(slurm=os.environ["SLURM_JOB_ID"],jobs={k:read(k) for k in doc["jobs"]})))
"""


def sha(b):
    return sha256(b).hexdigest()


def hashfile(p):
    h=sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):
            h.update(b)
    return h.hexdigest()


def pin(p):
    b=p.read_bytes()
    obj="HEAD:"+p.relative_to(ROOT).as_posix()
    ref=subprocess.run(["git","--no-replace-objects","cat-file","blob",obj],cwd=ROOT,
                       check=True,capture_output=True).stdout
    assert b==ref
    return b


def doc(p):
    return json.loads(pin(p))


def canonical(x):
    return json.dumps(x,sort_keys=True,allow_nan=False,separators=(",",":")).encode("ascii")


def published(family):
    base=BASE/family
    release=family+"1"
    cert=doc(base/(release+".json"))
    z=ROOT/"scratch"/("so3_"+family)/release/cert["archive"]
    assert hashfile(z)==cert["sha256"]
    with zipfile.ZipFile(z) as f:
        data=f.read("sources.json")
        assert sha(data)==cert["sources"]
        indexes=json.loads(data)
        assert f.namelist()==sorted([*indexes["files"],"sources.json"])
        for key,h in indexes["files"].items():
            assert sha(f.read(key))==h
        return cert,indexes


def load(family,stage):
    base=BASE/family
    proof_name=stage[:-1]+"_check"+stage[-1]
    raw=pin(base/"records"/(stage+".json"))
    rec=json.loads(raw)
    assert stage in STAGES[family] and rec["stage"]==stage
    assert rec["cluster"]=="ResearchCluster" and rec["directory"].endswith("/"+stage)
    assert re.fullmatch(r"/nfs/work/researcher/dqcp_so3_[A-Za-z0-9_/.-]+",rec["directory"])
    assert ".." not in rec["directory"]
    certificate=pin(base/"proofs"/(proof_name+".json"))
    review=doc(base/"reviews"/(proof_name+".json"))
    assert review["stage"]==proof_name and review["cleared"] is True
    assert review["proof"]==sha(certificate)
    assert review["review_sha256"]==sha(pin(base/"reviews"/(proof_name+".md")))
    proof=json.loads(certificate)
    assert proof["stage"]==proof_name and proof["verified"] is True
    assert proof["records"][stage]==sha(raw)
    info=proof["jobs"]
    audit,=set(info)-set(rec["jobs"])
    cert,table=published(family)
    assert table["files"]["raw/"+audit+".json"]==info[audit]["sha256"]
    local=ROOT/"scratch"/("so3_"+family)/stage
    assert hashfile(local/"manifest.json")==rec["manifest"]
    assert hashfile(local/"input.tar")==rec["source_tar"]
    return rec,proof,local,dict(stage=stage,study=family,source=sha(raw),proof=sha(certificate),
                               published=cert["sha256"],audit=audit,archive=rec["archive"])


def fetch(rec,proof):
    command=("set -eu; cd "+rec["directory"]+"; ulimit -c 0; umask 077; "
             "srun --partition=normal --job-name=so3_core --nodes=1 --ntasks=1 --cpus-per-task=1 "
             "--time=15 --mem=16G --kill-on-bad-exit=1 /usr/bin/python3 -I -B -S -")
    body="record="+repr(rec)+"\nproof="+repr(proof["jobs"])+"\n"+REMOTE
    got=subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=15",
                        "ResearchCluster",command],cwd=ROOT,input=body.encode(),capture_output=True,check=True)
    return json.loads(got.stdout)


def create():
    assert not RESULT.exists() and not PIN.exists()
    files,parts={},{}
    for family,stages in STAGES.items():
        for stage in stages:
            rec,proof,local,part=load(family,stage)
            assert hashfile(local/"sealed.tar")==rec["archive"]
            sealed={}
            with tarfile.open(local/"sealed.tar","r:") as tar:
                for t in tar.getmembers():
                    assert t.isfile() and ".." not in t.name and not t.name.startswith("/")
                    if t.name.endswith("/sealed.bin"):
                        label=Path(t.name).parent.name
                        assert label in rec["jobs"] and label not in sealed
                        sealed[label]=t.size
                    else:
                        assert t.size<1000000
                        files[stage+"/receipts/"+t.name]=tar.extractfile(t).read()
            data=fetch(rec,proof)
            assert sealed.keys()==data["jobs"].keys()==rec["jobs"].keys()
            part.update(reader=data["slurm"],jobs={})
            for label,j in data["jobs"].items():
                for name in ("result","runtime"):
                    key=stage+"/"+label+"/"+name+".json"
                    files[key]=j.pop(name).encode("ascii")
                rt=stage+"/receipts/scratch/so3_blind/"+label+"/receipt.json"
                art=json.loads(files[rt])["artifact"]
                part["jobs"][label]=dict(j,ciphertext=art,ciphertext_bytes=sealed[label])
            parts[stage]=part
            print("SEALED",stage,data["slurm"],len(sealed),flush=True)
    files["index.json"]=canonical(parts)
    RESULT.mkdir()
    with zipfile.ZipFile(RESULT/ZA,"x") as out:
        for name,b in sorted(files.items()):
            z=zipfile.ZipInfo(name)
            z.compress_type=zipfile.ZIP_DEFLATED
            z.create_system=3
            z.external_attr=0o100600<<16
            out.writestr(z,b)
    result=dict(schema="so3-summary/1",archive=ZA,sha256=hashfile(RESULT/ZA),
                files={k:sha(b) for k,b in sorted(files.items())},script=sha(pin(Path(__file__).resolve())))
    with PIN.open("xb") as f:
        f.write(json.dumps(result,indent=2,sort_keys=True).encode("ascii")+b"\n")


def verify(committed):
    receipt=doc(PIN) if committed else json.loads(PIN.read_bytes())
    assert receipt["schema"]=="so3-summary/1" and receipt["archive"]==ZA
    assert receipt["script"]==sha(pin(Path(__file__).resolve()))
    assert receipt["sha256"]==hashfile(RESULT/ZA)
    cnt=0
    with zipfile.ZipFile(RESULT/ZA) as z:
        assert z.namelist()==sorted(receipt["files"]) and z.testzip() is None
        assert all(sha(z.read(k))==v for k,v in receipt["files"].items())
        parts=json.loads(z.read("index.json"))
        assert set(parts)=={k for jobs in STAGES.values() for k in jobs}
        for family,stages in STAGES.items():
            for stage in stages:
                rec,proof,local,base=load(family,stage)
                info=parts[stage]
                assert {k:info[k] for k in base}==base and info["reader"].isdigit()
                assert set(info["jobs"])==set(rec["jobs"])
                prefix=stage+"/receipts/"
                assert sha(z.read(prefix+"manifest.json"))==rec["manifest"]
                for label,d in info["jobs"].items():
                    cnt+=1
                    meta=proof["jobs"][label]
                    rb=z.read(stage+"/"+label+"/result.json")
                    rt=z.read(stage+"/"+label+"/runtime.json")
                    assert sha(rb)==meta["sha256"] and sha(rt)==meta["runtime"]
                    assert json.loads(rt)["job"]==str(rec["jobs"][label]["id"])
                    assert d["vector_hash"]==json.loads(rb)["vector_hash"]
                    assert re.fullmatch(HEX,d["vector_hash"]) and d["state_bytes"]>0
                    assert d["arrays"] and all(v>0 for v in d["arrays"].values())
                    parent=prefix+"scratch/so3_blind/"+label+"/"
                    lock=z.read(parent+"freeze.json")
                    sealed=z.read(parent+"receipt.json")
                    assert sha(sealed)==meta["receipt"]==rec["jobs"][label]["receipt"]
                    assert sha(lock)==rec["jobs"][label]["freeze"]==json.loads(sealed)["freeze"]
                    assert json.loads(sealed)["artifact"]==d["ciphertext"]
                    assert z.read(parent+"VERIFIED").strip().decode()==sha(sealed)
    assert cnt==14
    print("PASS core",len(parts),cnt,len(receipt["files"]),receipt["sha256"])


if __name__=="__main__":
    assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.flags.dont_write_bytecode
    try:
        op,=sys.argv[1:]
        assert op in {"create","verify","pending"}
        if op=="create":
            create()
        verify(op=="verify")
    except BaseException as exc:
        import traceback
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno)
                                          for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
