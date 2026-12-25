"""Two single-root AB processes per channel. No change to the production schedule."""
from time import perf_counter
START = perf_counter()

from importlib.metadata import version
import os
from pathlib import Path
import resource
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from fixed import (NODES,ORDERS,ROLES,ROOT,THREADS,check_initial,digest,need,old_state,
                   read,save,state_gate)
from step import support
from worker import forbidden
from warm import AB,published


def setup(session):
    active = set(map(int,os.environ["DQCP_PINNED"].split(",")))
    need(len(active)==int(os.environ["SLURM_CPUS_PER_TASK"])==THREADS and
         os.sched_getaffinity(0)==active and NODES[session]==os.environ["SLURMD_NODENAME"]==
         os.uname().nodename.split(".")[0],"node or physical affinity")
    sys.path.insert(0,str(ROOT/"v0.3.0"))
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
    from pyblock2.driver.core import DMRGDriver
    from fsdmrg import paired,verify_state
    DMRGDriver.get_random_mps = verify_state._expand = paired.eigh = forbidden
    need(version("block2")=="0.5.4","unverified driver")
    original = DMRGDriver.dmrg
    def guarded(self,mpo,ket,**kw):
        need(kw.get("proj_mpss") is None and kw.get("proj_weights") is None and
             kw["n_sweeps"]==-1 and len(kw["noises"])==2 and getattr(ket,"nroots",1)==1,
             "unexpected solver path")
        return original(self,mpo,ket,**kw)
    DMRGDriver.dmrg = guarded


def usage():
    r = resource.getrusage(resource.RUSAGE_SELF)
    return dict(peak_kib=r.ru_maxrss,cpu_s=r.ru_utime+r.ru_stime,elapsed=perf_counter()-START)


def observe(engine):
    # Equivalent to the 1x1 generalized problem in move.single: no diagonalization.
    value = AB.measure(engine)
    need(abs(value["norm"]-1)<1e-8,"normalization failure")
    return value


def run(session,tag,scratch):
    from fsdmrg import ab,checkpoint,model,paired
    from fsdmrg.run import op_builders
    from fsdmrg.targets import TARGETS_AB
    role,method = tag
    p,cp,meta = old_state(role,session)
    cfg = p["cfg"]
    n,g,m = cfg["N"],p["target_g"],p["target_M"]
    need((n==6 and session=="six") or (n==14 and role==session and m==16000),"size")
    out = Path("runs")/tag
    out.mkdir()
    channel = "current" if role=="j" else "stress"
    sector,lam,_,_ = ROLES[role]
    target = TARGETS_AB[channel]
    need(sector==[target[k] for k in ("twos_a","twos_b","two_lz")],"wrong target")
    ident = dict(problem="ab-repeat14-v1",job=os.environ["SLURM_JOB_ID"],session=session,tag=tag,
                 source=digest("staged.sha256"),revision=read("revision.json")["sha"],N=n,g=g,
                 M=m,parent=p,channel=channel,sector=sector,penalty=lam,threads=THREADS,nroots=1)
    save(out/"identity.json",ident)
    d = ab.make_driver(n,*sector,scratch=scratch,n_threads=THREADS,n_mkl_threads=1,
                       stack_mem=cfg["stack_gib"]<<30)
    d.bw.b.Random.rand_seed(p["seed"])
    ops = {k:b() for k,b in op_builders(n,g).items() if k in ("H","C2","L2")}
    ops["P"] = model.pair_interaction(n)
    if lam:
        ops["aux"] = ops["H"]+ops["C2"].scaled(lam)
    mpo = {k:ab.build_mpo(d,op,name=k) for k,op in ops.items()}
    aux = mpo.pop("aux",mpo["H"])
    mpo["G"] = d.get_identity_mpo()
    ket,rec = checkpoint.restore(d,cp,meta["identity"],1)
    need(ket is not None and rec==meta["progress"] and checkpoint._state(d,ket)==meta["state"]
         and ket.dot==2,"wrong generation")
    engine = SimpleNamespace(d=d,ket=ket,ops=mpo)
    tick = perf_counter()
    initial = observe(engine)
    loaded = dict(measured=initial,difference=check_initial(p,initial),measure_s=perf_counter()-tick,
                  **usage())
    save(out/"transfer.json",loaded)
    print("TRANSFER",tag,loaded)
    before = support(ket)
    save(out/"support-0.json",before)
    start = ket.center
    rows = []
    while True:
        index = len(rows)
        dot = 1 if index==0 and method=="b" else 2
        noise = [cfg["later_noise"] if index==0 else 0.,0.]
        seed = p["seed"]+10+index
        d.bw.b.Random.rand_seed(seed)
        tick = perf_counter()
        if dot==1:
            ket,_ = d.adjust_mps(ket,dot=1)
            need(support(ket)==before,"state support changed on unpack")
        converted = perf_counter()-tick
        need(ket.dot==dot and ket.center==(0 if start==0 else ket.n_sites-dot),"wrong start")
        print("BEGIN",tag,index+1,"DOT",dot,"NOISE",noise,"M",m,"SEED",seed)
        tick = perf_counter()
        solver = paired.sweep(d,ket,aux,cfg,m,noise)
        dmrg_s = perf_counter()-tick
        need(len(solver.energies)==len(solver.discarded_weights)==2 and
             solver.me.dot==ket.dot==dot and ket.center==(0 if start==0 else ket.n_sites-dot),
             "incomplete sweep")
        tick = perf_counter()
        if dot==1:
            ket,_ = d.adjust_mps(ket,dot=2)
        converted += perf_counter()-tick
        need(ket.dot==2 and ket.center==start,"wrong terminal center")
        engine.ket = ket
        tick = perf_counter()
        val = observe(engine)
        measure_s = perf_counter()-tick
        row = dict(**val,M=m,dot=dot,seed=seed,noise=noise,sweeps=2*(index+1),
                   aux=val["E"]+lam*val["C2"],actual=int(ket.info.get_max_bond_dimension()),
                   discarded=list(solver.discarded_weights),aux_min=[list(s) for s in solver.energies],
                   dmrg_s=dmrg_s,measure_s=measure_s,convert_s=converted)
        d._dmrg = None
        del solver
        row.update(state_gate(role,row,rows[-1] if rows else None))
        after = support(ket)
        save(out/f"support-{index+1}.json",after)
        rows.append(row)
        tick = perf_counter()
        checkpoint.save(d,ket,out/"checkpoints",ident,dict(rows=rows))
        sealed = dict(manifest=published(out,index+1),checkpoint_s=perf_counter()-tick,**usage())
        save(out/f"round-{index+1}.json",dict(row=row,**sealed))
        print("BATCH",tag,index+1,row,sealed,flush=True)
        if row["stable"]:
            break
        before = after
    need(old_state(role,session)[0]==p,"parent changed")
    modules = {}
    for name,module in tuple(sys.modules.items()):
        if name.partition(".")[0] in ("fsdmrg","step","policy","fixed","worker","warm","design"):
            file = Path(module.__file__).resolve()
            modules[name] = file.relative_to(ROOT).as_posix()
    save(out/"result.json",dict(identity=ident,rows=rows,transfer=loaded,modules=modules,**usage()))
    print("DONE",tag,len(rows),flush=True)


if __name__=="__main__":
    session,tag = sys.argv[1:]
    need(tag in ORDERS[session],"wrong session")
    setup(session)
    with TemporaryDirectory(prefix=tag+"-",dir=Path("scratch").resolve()) as scratch:
        run(session,tag,scratch)
