"""Read one immutable Spin(5) T state with AB scalar contractions."""
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

START=perf_counter()


def need(ok,why):
    if not ok:
        raise ValueError(why)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def forbidden(*args,**kw):
    raise RuntimeError("no solve, full-state expansion or ED in a scalar readout")


def trace(stage):
    print("STEP",stage,perf_counter()-START,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)


# CONVERTER


def pieces(op,name):
    """Partition two-body operators without splitting any internal spin scalar."""
    if name not in ("P","H"):
        return (op,)
    need(not op.one and not op.const and op.two,"expected a pure interaction")
    terms=[type(op)() for _ in range(4)]
    for key,value in op.two.items():
        a,b,c,d=(j//4 for j in key)
        need(a+b==c+d,"orbital momentum mismatch")
        terms[(a+b)%4].two[key]=value
    need(all(t.two for t in terms) and sum(terms,type(op)())==op,"incomplete split")
    return terms


def measure(base,job,n,threads,tmp):
    import numpy as np
    import scipy.linalg as sla
    import scipy.sparse.linalg as spl
    from fsdmrg import ed
    for name in ("sector_states","matrix","_entries","apply_columns","lowest","classify"):
        setattr(ed,name,forbidden)
    for lib in (np.linalg,sla,spl):
        for name in ("eig","eigh","eigvals","eigvalsh","eigs","eigsh","lobpcg"):
            if hasattr(lib,name):
                setattr(lib,name,forbidden)
    from fsdmrg import ab,model,paired,verify_state
    from spin_dmrg import charged_verify,checkpoint,sweep
    from pyblock2.driver.core import DMRGDriver
    paired.sweep=sweep.solve=sweep.Sweeps.sweep=verify_state._expand=forbidden
    DMRGDriver.dmrg=DMRGDriver.get_random_mps=forbidden
    folder=base/"small/trial-04"/("trial-"+job)
    doc=read(folder/"result.json")
    cfg=doc["identity"]
    index=len(doc["rows"])
    row=doc["rows"][-1]
    cp=folder/"cp"
    manifest=cp/f"generation_{index:08d}"/"manifest.json"
    receipt=read(Path("../../revision.json"))
    target=(2*n,0,0,-4)
    source=digest(manifest)
    need(source==receipt["manifest"] and cfg["N"]==n and cfg["nroots"]==1
         and cfg["settings"]["algo"]=="spin" and cfg["sector"]==[0,0,4]
         and cfg["source"]==receipt["inputs"]==digest(folder.parent/"inputs.sha256")
         and digest(folder/"result.json")==receipt["result"] and receipt["parent"]==job,
         "parent identity")
    trace("start")
    hist,(rev,frames,x)=checkpoint.restore(cp,cfg,index)
    need(hist==read(folder/"sweeps.json") and not rev and len(hist)==2*index,"wrong generation")
    trace("restored")
    states,actual=charged_verify.state(n,frames,x,tuple(cfg["single"]),reflect=True)
    need(actual==target and len(states)==1,"reflection")
    del hist,frames,x
    trace("branched")
    workers=threads//4
    d=ab.make_driver(n,*target[1:],scratch=tmp,n_threads=workers,n_mkl_threads=1,
                     stack_mem={6:1,12:36}[n]<<30)
    need(int(d.bw.b.Global.threading.n_threads_global)==workers,"wrong thread count")
    ket=block2_state(d,states[0],target)
    del states
    trace("converted")
    unit=d.get_identity_mpo()

    def average(mpo):
        return float(paired.matrix(d,[ket],mpo)[0,0])

    norm=average(unit)
    need(abs(norm-1.)<1.e-8,"wrong input norm")
    values={}
    builders=dict(L2=lambda:model.l_squared(n),C2=lambda:model.casimir_sp4(n),
                  P=lambda:model.pair_interaction(n),H=lambda:model.hamiltonian(n,cfg["g"]))
    for name,build in builders.items():
        values[name]=0.
        for i,part in enumerate(pieces(build(),name)):
            mpo=ab.build_mpo(d,part,name=f"{name}{i}")
            values[name]+=average(mpo)/norm
            del mpo
            print("PART",name,i,values[name],flush=True)
            trace(name)
    after=average(unit)
    need(abs(after-1.)<1.e-8 and abs(after-norm)<1.e-8 and digest(manifest)==source,"changed state")
    values["slope"]=-values["P"]
    diff=dict(E=values["H"]-row["E"],**{k:values[k]-row[k] for k in ("L2","C2","slope")})
    actor=os.environ["SLURM_JOB_ID"]
    result=dict(input_job=job,worker_job=actor,N=n,manifest=source,generation=index,method="AB means",
                reflected=True,target=target,workers=workers,elapsed=perf_counter()-START,norm=norm,
                after=after,round=row,measured=values,difference=diff)
    with Path("trial-"+actor,"check.json").open("x") as f:
        json.dump(result,f,allow_nan=False,indent=1)
    print("MEANS",values,diff,flush=True)
    need(max(map(abs,diff.values()))<1.e-8,"inconsistent physical readout")


if __name__=="__main__":
    root,src,size=sys.argv[1:]
    nt=int(os.environ["SLURM_CPUS_PER_TASK"])
    need(nt=={6:8,12:16}[int(size)] and os.uname().nodename.split(".")[0]=="example-node-384-0",
         "wrong resource")
    with TemporaryDirectory(prefix="t-scalar-") as tmp:
        measure(Path(root),src,int(size),nt,tmp)
