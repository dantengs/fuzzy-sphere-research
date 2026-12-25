"""Keep the small projected coordinates from approved deterministic state files."""
import base64
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B -S")
sys.path.insert(0,str(Path(__file__).resolve().parent))
import compact_states as core

NAME="projected-coordinates.zip"
RECEIPT=core.HERE/"coordinates1.json"

REMOTE=r"""
import json,sys,io,os,zipfile,base64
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
out={}
def save(label,expected):
    rec=record["jobs"][label]
    assert label[2]=="t"
    job=doc["jobs"][label]
    # The initial control classified its entire external benchmark as a
    # reference workload. The actual producer roles are in cases.json.
    early=record["stage"] in {"cm1","cl1"}
    assert job["reference"] is early and job["entry"]=="control_worker" and not job["inputs"]
    assert job["expect"]==["result.json","states.npz"]
    allowed={"cases.json","control_worker.py","ladder.py","neutral.py"}
    if not early:
        allowed.add("filters.py")
    assert sorted(Path(k).name for k in job["files"])==sorted(allowed)
    root=base/"scratch"/"so3_blind"/label
    data=engine.payload(root,rec["receipt"],rec["freeze"])
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        raw=z.read("data/result.json")
        result=json.loads(raw)
        assert h(raw)==pins[label]["sha256"] and result["label"]==label
        assert result["case"]["kind"]=="trial" and result["case"]["n"]==int(label[3:])
        states=z.read("data/states.npz")
        assert h(states)==expected["vector_hash"]
    with zipfile.ZipFile(io.BytesIO(states)) as z:
        assert {x.filename:x.file_size for x in z.infolist()}==expected["arrays"]
        for name in z.namelist():
            if name in {"basis.npy","S.npy","J.npy","T.npy"}:
                continue
            b=z.read(name)
            assert b.startswith(b"\x93NUMPY") and len(b)<310000
            out[label+"/"+name]=[h(b),base64.b64encode(b).decode("ascii")]
for k,v in inventory.items():
    if k[2]=="t":
        save(k,v)
print(json.dumps(dict(files=out,reader=os.environ["SLURM_JOB_ID"])))
"""


def contents():
    core.verify(True)
    with zipfile.ZipFile(core.RESULT/core.ZA) as z:
        return json.loads(z.read("index.json"))


def expected(index):
    keep={f"{k}_{kind}_{i}.npy" for k in "SJT" for kind in ("frame","ritz")
          for i in (1,2,4,8,12,16,24,32,48,64)}
    result={}
    for part in index.values():
        for k,v in part["jobs"].items():
            a=v["arrays"]
            if k[2]=="r":
                assert set(a)=={"modes.npy","basis.npy"}
            else:
                assert k[2]=="t" and set(a)==keep|{"basis.npy","S.npy","J.npy","T.npy"}
                for f in keep:
                    result[k+"/"+f]=a[f]
    assert len(result)==420
    return result


def get():
    assert not RECEIPT.exists() and not (core.RESULT/NAME).exists()
    index=contents()
    desired=expected(index)
    entries={}
    jobs={}
    for stage,part in index.items():
        rec,evidence,_,_=core.load(part["study"],stage)
        cmd=("set -eu; cd "+rec["directory"]+"; umask 077; ulimit -c 0; "
             "srun --partition=normal --job-name=so3_coords --nodes=1 --ntasks=1 --cpus-per-task=1 "
             "--time=10 --mem=4G --kill-on-bad-exit=1 /usr/bin/python3 -I -B -S -")
        src="record="+repr(rec)+"\ninventory="+repr(part["jobs"])+"\npins="+repr(evidence["jobs"])+"\n"+REMOTE
        proc=subprocess.run(["ssh","-o","BatchMode=yes","-o","ConnectTimeout=15","ResearchCluster",cmd],
                            input=src.encode(),cwd=core.ROOT,capture_output=True,check=True)
        doc=json.loads(proc.stdout)
        jobs[stage]=doc["reader"]
        assert jobs[stage].isdigit()
        for f,(pin,x) in doc["files"].items():
            assert f not in entries and f.split("/")[0] in part["jobs"]
            b=base64.b64decode(x,validate=True)
            assert len(b)==desired[f] and sha256(b).hexdigest()==pin
            entries[f]=b
        print("SEALED",stage,jobs[stage],flush=True)
    assert entries.keys()==desired.keys()
    with zipfile.ZipFile(core.RESULT/NAME,"x") as z:
        for key,b in sorted(entries.items()):
            member=zipfile.ZipInfo(key)
            member.create_system=3
            member.external_attr=0o100600<<16
            member.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(member,b)
    receipt=dict(schema="so3-frames/1",readers=jobs,filename=NAME,core=core.sha(core.pin(core.PIN)),
                 source=core.sha(core.pin(Path(__file__).resolve())),archive=core.hashfile(core.RESULT/NAME),
                 files={k:core.sha(b) for k,b in sorted(entries.items())})
    with RECEIPT.open("xb") as f:
        f.write(json.dumps(receipt,sort_keys=True,indent=2).encode("ascii")+b"\n")


def verify(committed):
    index=contents()
    kept=expected(index)
    proof=core.doc(RECEIPT) if committed else json.loads(RECEIPT.read_bytes())
    assert proof["schema"]=="so3-frames/1" and proof["filename"]==NAME
    assert core.sha(core.pin(core.PIN))==proof["core"]
    assert core.sha(core.pin(Path(__file__).resolve()))==proof["source"]
    assert core.hashfile(core.RESULT/NAME)==proof["archive"]
    assert proof["readers"].keys()==index.keys()
    assert proof["files"].keys()==kept.keys()
    with zipfile.ZipFile(core.RESULT/NAME) as z:
        assert z.namelist()==sorted(kept) and z.testzip() is None
        for key,length in kept.items():
            b=z.read(key)
            assert len(b)==length and b.startswith(b"\x93NUMPY")
            assert core.sha(b)==proof["files"][key]
    print("PASS projected",len(kept),proof["archive"])


if __name__=="__main__":
    try:
        op,=sys.argv[1:]
        assert op in {"create","verify","pending"}
        if op=="create":
            get()
        verify(op=="verify")
    except BaseException as exc:
        import traceback
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno)
                                          for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
