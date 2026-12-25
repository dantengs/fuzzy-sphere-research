"""Run a warm T solver or a read-only endpoint check in a fresh Slurm process."""
from time import perf_counter
START = perf_counter()

import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from design import G, HERE, METHODS, NODE, TOL, digest, need, parent, read, save, transfer


def forbidden(*args,**kwargs):
    raise RuntimeError("ED and dense eigensolver entry points disabled in the T warm experiment")


def setup(root,n,method,mode):
    need(n in G and method in METHODS and mode in ("solve","check"),"unexpected problem")
    nt = int(os.environ["SLURM_CPUS_PER_TASK"])
    active = set(map(int,os.environ["DQCP_PINNED"].split(",")))
    need(os.environ["SLURMD_NODENAME"]==os.uname().nodename.split(".")[0]==NODE and
         nt==16==len(active) and os.sched_getaffinity(0)==active,"node or affinity")
    v3,v4 = root/"v0.3.0",root/"v0.4.0"
    sys.path[1:1] = [str(v4),str(v4/"tools"),str(v3),str(v3/"tests")]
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
    if mode=="check":
        from spin_dmrg import sweep
        from fsdmrg import paired
        sweep.solve = sweep.Sweeps.sweep = paired.sweep = forbidden
    return nt


def imports(root,mode,method):
    modules = {"spin_dmrg","fsdmrg","scripts","env_batch","tools","native_gemm"}
    expected = {}
    for line in (root/"source.sha256").read_text().splitlines():
        h,k = line.split("  ",1)
        expected[k] = h
    loaded = {}
    for name,m in tuple(sys.modules.items()):
        if name.split(".")[0] in modules and getattr(m,"__file__",None):
            f = Path(m.__file__).resolve()
            rel = f.relative_to(root).as_posix()
            need(expected[rel]==digest(f),f"unexpected module {name}")
            loaded[name] = rel
    if mode=="check":
        need({"spin_dmrg.charged_verify","spin_dmrg.jt_verify","tools.verify_join"}<=loaded.keys(),
             "wrong verifier")
    elif method=="spin":
        need({"spin_dmrg.sweep","native_gemm","env_batch.benchmark"}<=loaded.keys(),"wrong engine")
    else:
        need({"fsdmrg.paired","fsdmrg.ab"}<=loaded.keys(),"wrong AB")
    for name in ("design","warm"):
        need(Path(sys.modules[name].__file__).resolve()==HERE/(name+".py"),"wrong adapter")
    return loaded


def solve(n,method,nt,tmp,out):
    from warm import AB,Spin
    folder,meta,seal = parent(n,method)
    prior,old = meta["identity"],meta["rows"][-1]
    g = G[n]
    cap = old["M"]
    cfg = prior["settings"]
    settings = dict(algo=method,caps=[cap,cap],extra=cfg["extra"],center=cfg.get("center"),
                    expanded_cuts=[n//2] if method=="spin" else [],noise=0.)
    identity = dict(problem="T-warm-v1",N=n,g=g,seed=prior["seed"],threads=nt,sector=[0,0,4],
                    nroots=1,settings=settings,source=digest("inputs.sha256"),parent=seal,
                    revision=read("revision.json")["sha"],job=os.environ["SLURM_JOB_ID"],
                    penalty_C2=prior["penalty_C2"])
    engine = (Spin if method=="spin" else AB)(identity,tmp,folder,meta)
    setup_s = perf_counter()-START
    t = perf_counter()
    start = transfer(old,prior["g"],engine.measure(),g)
    start["measure_s"] = perf_counter()-t
    save(out/"transfer.json",start)
    print("TRANSFER",start)
    rows = []
    for i in range(2):
        t = perf_counter()
        report = engine.round(i)
        evolve = perf_counter()-t
        t = perf_counter()
        obs = engine.measure()
        need(abs(obs["norm"]-1)<TOL and obs["L2"]>6-TOL and obs["C2"]>-TOL,"bad quantum numbers")
        measure = perf_counter()-t
        t = perf_counter()
        seal_out = engine.publish(out,rows)
        save_s = perf_counter()-t
        row = dict(index=i,M=cap,sweeps=2*i+2,dmrg_s=evolve,measure_s=measure,
                   checkpoint_s=save_s,manifest=seal_out,elapsed=perf_counter()-START,**report,**obs)
        rows.append(row)
        print("ROUND",row)
        save(out/f"step-{i}.json",row)
    need(parent(n,method)[2]==seal,"parent changed")
    if method=="spin":
        save(out/"sweeps.json",engine.history)
    save(out/"result.json",dict(identity=identity,setup_s=setup_s,transfer=start,rows=rows))


def main(n,method,mode):
    snapshot = Path("snapshot").resolve()
    nt = setup(snapshot,n,method,mode)
    out = Path("warm")/method
    with TemporaryDirectory(prefix="t-warm-") as tmp:
        if mode=="solve":
            out.mkdir()
            solve(n,method,nt,tmp,out)
        else:
            from warm import verify
            verify(n,method,nt,tmp,out)
    save(out/f"{mode}-imports.json",imports(snapshot,mode,method))
    print("VERIFIED",n,method,mode)


if __name__=="__main__":
    main(int(sys.argv[1]),*sys.argv[2:])
