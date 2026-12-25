"""Check actual worker BLAS, precision, threads and binary hashes without exporting data."""
import json
from pathlib import Path
import re
import subprocess
import sys
import traceback

assert __debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode
sys.path.insert(0,str(Path(__file__).resolve().parent))
from proof import HERE, PREFIX, ROOT, PARENT, d, digest, git, slurm_reader

CHECK=r"""
import io, json, os, re, sys, zipfile
from pathlib import Path
from hashlib import sha256
assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
assert os.environ["SLURM_CPUS_PER_TASK"]=="1"
assert Path.cwd().resolve()==Path(sources[-1]["directory"])
def sha(b):
    return sha256(b).hexdigest()
def check(record,label,job,base,manifest):
    held=proofs[label]
    parent=base/"scratch/so3_blind"/label
    assert job["receipt"]==held["receipt"]
    data=engine.payload(parent,job["receipt"],job["freeze"])
    lock=json.loads((parent/"freeze.json").read_bytes())
    assert lock["manifest"]==record["manifest"] and lock["job"]==manifest["jobs"][label]
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        rt=z.read("runtime.json")
        assert sha(rt)==held["runtime"]
        run=json.loads(rt)
        assert run["job"]==str(job["id"]) and run["node"].split(".")[0]==job["node"].split(".")[0]
        libs=[x for x in run["metrics"]["blas"] if x["user_api"]=="blas"]
        assert libs and all(x["num_threads"]==1 and x["architecture"]=="Haswell" and
                            x["internal_api"]=="openblas" and sha(Path(x["filepath"]).read_bytes())==x["hash"]
                            for x in libs)
        fingerprints=sorted(x["hash"] for x in libs)
        bits=None
        if label[2] in "ar" and lock["job"]["entry"]=="paired_worker":
            with np.load(io.BytesIO(z.read("data/raw.npz")),allow_pickle=False) as npz:
                names={k for k in npz.files if k.endswith("_meta")}
                assert names=={str(i)+"_"+k+"_meta" for i in plan[label]["sizes"] for k in "SJ"}
                sizes=[npz[k] for k in sorted(names)]
                assert all(v.shape==(6,) and v.dtype==np.uint64 and int(v[4])==64 for v in sizes)
                bits=64
        return dict(runtime=sha(rt),kernels=fingerprints,mantissa=bits)

root=Path.cwd()
for rec in sources:
    base=Path(rec["directory"])
    assert base.resolve()==base and base.parent==root.parent
    raw=(base/"manifest.json").read_bytes()
    assert sha(raw)==rec["manifest"]
    cfg=json.loads(raw)
    assert cfg["supervisor"]==supervisor
    for p,h in supervisor.items():
        assert sha((base/p).read_bytes())==h
sys.path.insert(0,str(root/"experiments/so3_mc/n12"))
import engine
assert Path(engine.__file__).resolve()==root/"experiments/so3_mc/n12/engine.py"
os.environ["OPENBLAS_CORETYPE"]="Haswell"
import numpy as np
assert np.finfo(np.longdouble).nmant==63 and np.__version__=="2.0.2"
receipt={}
for rec in sources:
    base=Path(rec["directory"])
    cfg=json.loads((base/"manifest.json").read_bytes())
    for k,v in rec["jobs"].items():
        assert k not in receipt
        receipt[k]=check(rec,k,v,base,cfg)
print(json.dumps(dict(reader=os.environ["SLURM_JOB_ID"],jobs=receipt),sort_keys=True))
"""


def run(step):
    def locked(rel):
        path=HERE/rel
        b=path.read_bytes()
        assert git("cat-file","blob","HEAD:"+PREFIX+rel)==b
        return b
    spec=json.loads(locked("plan.json"))["stages"]
    assert step in spec and "source" in spec[step]
    pair=[spec[step]["source"],step]
    proof=locked("proofs/"+step+".json")
    evidence=json.loads(proof)
    assert evidence["verified"] is True and evidence["stage"]==step
    dest=HERE/"proofs"/("runtime_"+step+".json")
    assert not dest.exists()
    rows=[]
    for t in pair:
        raw=locked("records/"+t+".json")
        assert digest(raw)==evidence["records"][t]
        info=json.loads(raw)
        assert info["directory"]==PARENT+"/"+t and info["stage"]==t
        assert set(info["jobs"])==set(spec[t]["jobs"])
        rows.append(info)
    cases={k:v["cases"] for k,v in spec[pair[0]]["jobs"].items()}
    supervisor={s:evidence["sources"][s] for s in ["experiments/so3_mc/blind.py",
               "experiments/so3_mc/n12/engine.py","experiments/so3_mc/n12/batch.sh"]}
    env=dict(sources=rows,supervisor=supervisor,proofs=evidence["jobs"],plan=cases)
    code=("".join(k+"="+repr(v)+"\n" for k,v in env.items())+CHECK).encode()
    cmd=slurm_reader(PARENT+"/"+step)
    out=subprocess.run(["ssh",*d.SSH,d.TARGET,cmd],cwd=ROOT,capture_output=True,input=code)
    assert out.returncode==0
    result=json.loads(out.stdout)
    assert set(result)=={"reader","jobs"} and re.fullmatch("[0-9]+",result["reader"])
    assert set(result["jobs"])==set(evidence["jobs"])
    for k,v in result["jobs"].items():
        assert set(v)=={"runtime","kernels","mantissa"}
        assert v["runtime"]==evidence["jobs"][k]["runtime"]
        assert v["kernels"] and all(re.fullmatch(d.HEX,h) for h in v["kernels"])
        sample=k in cases and cases[k]["kind"] in ("sample","reverse")
        assert v["mantissa"]==(64 if sample else None)
    result.update(proof=digest(proof),stage=step,script=digest(locked("runtime_probe.py")),
                  payload=digest(code),threads=1,architecture="Haswell",producer_bits=64)
    d.write(dest,result)
    print("PASS runtime",step,result["reader"],len(result["jobs"]),digest(dest.read_bytes()))


if __name__=="__main__":
    try:
        run(*sys.argv[1:])
    except BaseException as exc:
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno)
                                           for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
