"""Cold T-state DMRG only, with a locked node, thread topology and non-ED guard."""
from time import perf_counter, time
t0 = perf_counter()

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import tempfile


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def forbidden(*args, **kwargs):
    raise RuntimeError("ED and dense eigenproblem entry points disabled in this benchmark")


p = argparse.ArgumentParser(description=__doc__)
p.add_argument("N", type=int, choices=(6,8,10))
p.add_argument("algo", choices=("spin","ab"))
p.add_argument("caps", type=int, nargs="+", help="multiplets for each two-sweep round")
p.add_argument("--extra", type=int, default=0)
p.add_argument("--center", choices=("all","after-cold"), help="compress only at the central cut")
p.add_argument("--audit", action="store_true", help="also check the last rightward state via AB QR")
a = p.parse_args()
n = a.N
g = {6:.8614354464649371,8:.8903705662882018,10:.9437}[n]
seed = 1200702+n*10000+102
threads = int(os.environ["SLURM_CPUS_PER_TASK"])
worker = [int(c) for c in os.environ["DQCP_PINNED"].split(",")]
need(os.sched_getaffinity(0)==set(worker) and len(worker)==threads and 1<=threads<=64
     and os.uname().nodename.split(".")[0]=="example-node-384-0", "pinning or node")
need(min(a.caps)>0 and a.extra>=0 and (a.algo=="spin" or not (a.extra or a.audit))
     and (a.center is None or a.extra>0), "mode")
folder = Path("trial-"+os.environ["SLURM_JOB_ID"])
identity = dict(N=n,g=g,seed=seed,threads=threads,sector=[0,0,4],nroots=1,
                settings=vars(a),source=sha256(Path("inputs.sha256").read_bytes()).hexdigest())
rows = []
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


def record(index, cap, solve_s, measure_s, checkpoint_s, energy, l2, c2, norm, **info):
    need(np.isfinite(energy+l2+c2+norm) and abs(norm-1.)<1.e-8 and l2>=6-1.e-8
         and c2>=-1.e-8, "bad physical sector or norm")
    row = dict(index=index,M=cap,sweeps=2*(index+1),dmrg_s=solve_s,measure_s=measure_s,
               checkpoint_s=checkpoint_s,E=energy,L2=l2,C2=c2,norm=norm,
               elapsed=perf_counter()-t0,end=time(),peak_kib=resource.getrusage(0).ru_maxrss,
               cpu_s=sum(resource.getrusage(0)[:2]),**info)
    rows.append(row)
    print("ROUND",json.dumps(row,allow_nan=False),flush=True)
    with (folder/("step-%02d.json"%index)).open("x") as f:
        json.dump(row,f,indent=1,allow_nan=False)


def ab_path(scratch):
    from fsdmrg import ab, checkpoint, model, paired
    from fsdmrg.run import op_builders
    from fsdmrg.targets import TARGETS_AB
    spec = TARGETS_AB["stress"]
    need([spec[k] for k in ("twos_a","twos_b","two_lz")]==identity["sector"],"AB sector")
    cfg = dict(keep_one=True,full_fci=False,lowmem_noise=True,threshold=1.e-14,subspace=16)
    identity.update(config=cfg,penalty_C2=8.)
    d = ab.make_driver(n,*identity["sector"],scratch=scratch,n_threads=threads,
                       n_mkl_threads=1,stack_mem={6:1,8:3,10:8}[n]<<30)
    ops = {k:build() for k,build in op_builders(n,g).items() if k in ("H","L2","C2")}
    ops["P"] = model.pair_interaction(n)
    mpo = {k:ab.build_mpo(d,op,name=k) for k,op in ops.items()}
    mpo["G"] = d.get_identity_mpo()
    aux = ab.build_mpo(d,ops["H"]+ops["C2"].scaled(8.),name="aux")
    d.bw.b.Random.rand_seed(seed)
    ket = d.get_random_mps(tag="KET",bond_dim=a.caps[0],nroots=1,full_fci=False,dot=2)
    setup = perf_counter()-t0
    for i, cap in enumerate(a.caps):
        noises = [1.e-5,1.e-6] if i==0 else [1.e-7 if cap>a.caps[i-1] else 0.,0.]
        d.bw.b.Random.rand_seed(seed+100*i+10)
        t = perf_counter()
        run = paired.sweep(d,ket,aux,cfg,cap,noises)
        dt = perf_counter()-t
        info = dict(loss=list(run.discarded_weights),ritz=[list(s) for s in run.energies],
                    actual=int(ket.info.get_max_bond_dimension()),noises=noises)
        need(len(info["loss"])==len(info["ritz"])==2,"incomplete sweep")
        d._dmrg = None
        del run
        t = perf_counter()
        v = d.copy_mps(ket,tag="JJ")
        d.adjust_mps(v,dot=1)
        m = {k:float(paired.matrix(d,[v],op)[0,0]) for k,op in mpo.items()}
        tm = perf_counter()-t
        t = perf_counter()
        checkpoint.save(d,ket,folder/"cp",identity,dict(index=i,earlier=rows,last=m))
        dtc = perf_counter()-t
        record(i,cap,dt,tm,dtc,*(m[k]/m["G"] for k in ("H","L2","C2")),m["G"],
               slope=-m["P"]/m["G"],**info)
    return setup


def edge(run,h,live):
    """One-site environments at either end of a completed one-root sweep."""
    from scripts.calibration_speed.boundary import _edge
    from spin_dmrg import sweep as s
    k = n-1 if run.rev else 1
    if live:
        left,right = run.blocks[k-1][0],run.blocks[k+1][0]
    else:
        left,right = s.Block(),s.boundary(run.single)
        for j in (range(1,k) if run.rev else range(n-1,1,-1)):
            w = run.frames[j]
            old = left if run.rev else right
            idx = j-1 if run.rev else j
            paths,dims = s.layout(old.dims,idx,n,w)
            new = s.grow(old,h,idx,not run.rev,paths,dims,frames=w)
            if run.rev:
                left = new
            else:
                right = new
    al,dl = _edge(left.dims,k-1,n,set(run.x))
    ar,dr = _edge(right.dims,k,n,{s.partner(q,n) for q in run.x})
    L = s.grow(left,h,k-1,False,al,dl)
    R = s.grow(right,h,k,True,ar,dr)
    plan,_ = s.prepare(h,k,L,R,threads)
    need(set(plan.sizes)==set(run.x),"incomplete edge")
    v, = s.pack(plan,run.x)
    norm = float(v@v)
    return float((v@plan.apply(v))/norm+h.shift),norm


def spin_path():
    from env_batch.benchmark import Batch
    from spin_dmrg import sweep,expand,checkpoint
    batch = Batch()
    sweep.grow = expand.grow = batch.grow
    identity.update(tol=1.e-7,space=16,single=[0,0,0,-4],penalty_C2=0.)
    run = sweep.Sweeps(n,g,threads,seed,a.caps[0],a.extra,tol=identity["tol"],
                       space=identity["space"],single=tuple(identity["single"]))
    angular = sweep.Model(n,None,1.)
    density = sweep.Model(n,0.,0.)
    setup = perf_counter()-t0
    history = []
    for i,cap in enumerate(a.caps):
        t = perf_counter()
        cuts = [n//2] if a.center else None
        first = [] if a.center=="after-cold" and i==0 else cuts
        pair = [run.sweep(cap,expanded_cuts=k) for k in (first,cuts)]
        dt = perf_counter()-t
        history.extend(pair)
        records = [r for s in pair for r in s["records"]]
        need(not run.rev and len(records)==2*(n-1) and
             all(r["method"] in ("scalar","block2-olsen") for r in records),"bad sweep method")
        t = perf_counter()
        energy,norm = edge(run,run.models[0],True)
        l2,norm2 = edge(run,angular,False)
        h0,norm0 = edge(run,density,False)
        need(max(abs(norm-norm2),abs(norm-norm0))<1.e-9 and
             abs(energy-pair[-1]["aux"][0])<1.e-8,"wrong edge")
        tm = perf_counter()-t
        t = perf_counter()
        checkpoint.save(folder/"cp",identity,history,run.state())
        dtc = perf_counter()-t
        info = {k:sum(r[k] for r in records) for k in ("env","setup","solve","napply")}
        record(i,cap,dt,tm,dtc,energy,l2,0.,norm,slope=(energy-h0)/g,
               loss=[max(r["loss"][0] for r in s["records"] if "loss" in r) for s in pair],
               ritz=[s["aux"] for s in pair],actual=max(r.get("used",0) for r in records),
               local_resid=max(r["residual"][0] for r in records),**info)
    with (folder/"sweeps.json").open("x") as f:
        json.dump(history,f,indent=1,allow_nan=False)
    if a.audit:
        t = perf_counter()
        from spin_dmrg import charged_verify
        old,state = checkpoint.restore(folder/"cp",identity)
        need(old==history,"corrupt checkpoint")
        run = sweep.Sweeps(n,g,threads,seed,a.caps[0],a.extra,tol=identity["tol"],
                           space=identity["space"],single=tuple(identity["single"]),state=state)
        ea,_ = edge(run,run.models[0],True)
        need(abs(ea-rows[-1]["E"])<1.e-8,"restart")
        solved = run.sweep(a.caps[-1],expanded_cuts=cuts)
        e,_ = edge(run,run.models[0],True)
        l2,_ = edge(run,angular,False)
        audit = charged_verify.measure(run,g,threads)
        audit.update(restored=ea,sweep=solved,edge_H=e,edge_L2=l2,elapsed=perf_counter()-t)
        with (folder/"audit.json").open("x") as f:
            json.dump(audit,f,indent=1,allow_nan=False)
        print("AUDIT",e,l2,audit["H"],audit["L2"],audit["C2"],flush=True)
        need(max(abs(audit["H"]-e),abs(audit["L2"]-l2),abs(audit["C2"]))<1.e-8,"AB mapping")
    return setup


if __name__=="__main__":
    print("START",identity,flush=True)
    if a.algo=="spin":
        setup = spin_path()
    else:
        with tempfile.TemporaryDirectory(prefix="ab-t-") as scratch:
            setup = ab_path(scratch)
    with (folder/"result.json").open("x") as f:
        json.dump(dict(identity=identity,setup=setup,rows=rows,elapsed=perf_counter()-t0),
                  f,indent=1,allow_nan=False)
