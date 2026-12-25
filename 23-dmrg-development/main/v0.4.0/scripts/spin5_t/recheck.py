"""Independent checks at the timed checkpoint. Never update or optimize the state."""
from collections import Counter
from functools import partial
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
import tempfile
from time import perf_counter


def need(ok,text):
    if not ok:
        raise RuntimeError(text)


def forbidden(*args,**kwargs):
    raise RuntimeError("no ED, DMRG, or eigenproblems in the readout")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


n,mode,group,source_job = sys.argv[1:]
n = int(n)
threads = int(os.environ["SLURM_CPUS_PER_TASK"])
worker = [int(c) for c in os.environ["DQCP_PINNED"].split(",")]
need(os.sched_getaffinity(0)==set(worker) and len(worker)==threads and 1<=threads<=64
     and os.uname().nodename.split(".")[0]=="example-node-384-0", "pinning or node")
need(n in (6,8,10) and mode=="check"
     and group in ("trial-03","trial-04","repeat-01/ab","repeat-01/spin") and
     source_job.isdecimal(),"source")
import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spl
from fsdmrg import ed
for routine in ("sector_states","matrix","apply_columns","lowest","classify","_entries"):
    setattr(ed,routine,forbidden)
for lib in (np.linalg,sla,spl):
    for routine in ("eig","eigh","eigvals","eigvalsh","eigs","eigsh","lobpcg"):
        if hasattr(lib,routine):
            setattr(lib,routine,forbidden)
from fsdmrg import ab, checkpoint as abcp, verify_reduced as qr
from spin_dmrg import charged_verify, checkpoint, jt_verify, stream_verify, sweep
from tools.verify_join import native_form
sweep.solve = sweep.Sweeps.sweep = forbidden


def measure(tmp):
    base = Path("..")/group
    src = base/("trial-"+source_job)
    data = read(src/"result.json")
    ident = data["identity"]
    cfg = ident["settings"]
    rows = data["rows"]
    need(ident["source"]==digest(base/"inputs.sha256") and ident["N"]==n
         and ident["nroots"]==1 and ident["sector"]==[0,0,4] and len(rows)==len(cfg["caps"]),
         "unrecognized checkpoint")
    row = rows[-1]
    generation = len(rows)
    cp = src/"cp"
    manifest = cp/("generation_%08d"%generation)/"manifest.json"
    source = digest(manifest)
    spin = cfg["algo"]=="spin"
    target = (2*n,0,0,-4 if spin else 4)
    start = perf_counter()
    d = ab.make_driver(n,*target[1:],scratch=tmp,n_threads=threads,n_mkl_threads=1,
                       stack_mem=1<<30)
    if spin:
        hist,(rev,frames,x) = checkpoint.restore(cp,ident,generation)
        need(not rev and hist==read(src/"sweeps.json") and len(hist)==row["sweeps"],
             "only frozen left-ending checkpoints are accepted")
        states,actual = charged_verify.state(n,frames,x,tuple(ident["single"]),reflect=True)
        need(target==actual,"wrong reflected momentum")
    else:
        ket,progress = abcp.restore(d,cp,ident,1)
        need(progress["earlier"]==rows[:-1] and progress["index"]==row["index"],
             "AB fallback to a different generation")
        states = [qr._state(d,ket,"CHECK",target)]
    load = perf_counter()-start
    stats = Counter()
    form = native_form(stream_verify._form,stats,True,None)
    columns = partial(jt_verify.columns,append=partial(jt_verify.packed_append,form=form))
    out = charged_verify.check(d,states,target,ident["g"],columns=columns,pair=True)
    out["slope"] = -out["P"]
    diff = dict(E=out["H"]-row["E"],**{k:out[k]-row[k] for k in ("L2","C2","slope")})
    result = dict(input_job=source_job,source=group,N=n,method=cfg["algo"],manifest=source,
                  worker_job=os.environ["SLURM_JOB_ID"],generation=generation,reflected=spin,
                  target=target,load_s=load,elapsed=perf_counter()-start,stats=stats,
                  measured=out,difference=diff,round=row)
    print("CHECK",json.dumps(result,allow_nan=False))
    path = Path("trial-"+os.environ["SLURM_JOB_ID"])/"check.json"
    with path.open("x") as f:
        json.dump(result,f,allow_nan=False,indent=1)
    need(stats["L_products"] and stats["R_products"] and source==digest(manifest)
         and max(map(abs,diff.values()))<1.e-8,"measurement disagrees with timed state")


with tempfile.TemporaryDirectory(prefix="ab-recheck-") as tmp:
    measure(tmp)
