"""Compare full-chain wave functions of already completed workers. No sweeps."""
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import sys
from time import perf_counter,process_time

import numpy as np
from spin_dmrg import checkpoint,sweep
from spin_dmrg.exclusion import overlap
from trial import require,save,record,G


def forbidden(*args,**kwargs):
    raise RuntimeError("read-only overlap check")


SCHEDULE = [(6,256,10,44628,44641),(8,2400,10,44631,44645),(10,3000,8,44646,44658)]


def get_tensors(job,stage,mode,n,cap,steps,hashes):
    root = Path("..")/stage
    work = root/f"split-{job}-16"
    source = work/mode
    terminal = (root/"logs"/f"{job}.final").read_text()
    require(" JobState=COMPLETED " in terminal and " ExitCode=0:0 " in terminal,"incomplete source")
    ident = json.loads((source/"config.json").read_bytes())
    result = json.loads((work/"comparison.json").read_bytes())
    require(ident["mode"]==mode and ident["N"]==result["n"]==n and
            ident["threads"]==result["nt"]==16 and ident["seed"]==1200702+10000*n and
            ident["g"]==G and ident["cap"]==result["cap"]==cap and result["sweeps"]==steps and
            ident["source"]==(root/"commit").read_text().strip(),"wrong state")
    cp = source/"checkpoints"
    doc = cp/f"generation_{steps:08d}"/"manifest.json"
    hashes[str(doc)] = sha256(doc.read_bytes()).hexdigest()
    history,(rev,frames,x) = checkpoint.restore(cp,ident,steps)
    require(len(history)==steps and not rev and sha256(doc.read_bytes()).hexdigest()==hashes[str(doc)],
            "unexpected endpoint")
    return sweep.end_sites(n,frames,x,not rev)


def verify(n,cap,steps,left,right):
    hashes = {}
    start,cpu = perf_counter(),process_time()
    twin,vac,exc = (get_tensors(left,"s1",k,n,cap,steps,hashes) for k in ("pair","vacuum","S"))
    other,local = (get_tensors(right,"s2",k,n,cap,steps,hashes) for k in ("pair","percut"))
    orth = abs(float(overlap(vac,exc)[0,0]))
    norm = max(float(np.max(abs(overlap(a,a)-np.eye(m))))
               for a,m in ((twin,2),(vac,1),(exc,1),(other,2),(local,2)))
    matrices = dict(pair_baselines=overlap(twin,other),
                    independent=np.column_stack((overlap(twin,vac),overlap(twin,exc))),
                    local=overlap(other,local))
    result = dict(n=n,steps=steps,M=cap,g=G,manifests=hashes,
                  overlap={k:a.tolist() for k,a in matrices.items()},max_gram=norm,orth=orth,
                  wall_s=perf_counter()-start,cpu_s=process_time()-cpu,
                  peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    record("OVERLAP",**result)
    require(max(norm,orth)<1.e-9 and np.max(abs(abs(matrices["pair_baselines"])-np.eye(2)))<1.e-8,
            "norm, exclusion or common parent mismatch")
    for name,a in matrices.items():
        require(a.shape==(2,2) and np.isfinite(a).all() and
                min(abs(a[0,0]),abs(a[1,1]))>max(abs(a[0,1]),abs(a[1,0])),"ambiguous assignment")
        if n<=8:
            require(np.max(abs(abs(a)-np.eye(2)))<1.e-8,"small-system state mismatch")
    return result


if __name__=="__main__":
    require(len(os.sched_getaffinity(0))==1 and "fsdmrg.ed" not in sys.modules,"wrong worker")
    sweep.Sweeps.__init__ = sweep.Sweeps.sweep = sweep.solve = forbidden
    dest = Path(f"split-{os.environ['SLURM_JOB_ID']}-1")
    dest.mkdir()
    records = []
    for spec in SCHEDULE:
        records.append(verify(*spec))
    require("fsdmrg.ed" not in sys.modules,"unwanted dependency")
    save(dest/"result.json",records)
