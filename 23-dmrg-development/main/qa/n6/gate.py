"""Run only the published N=6 production pathways. Reference levels never enter a solve."""
import ast
import hashlib
import json
import os
from pathlib import Path
import sys


def need(ok,reason):
    if not ok:
        raise RuntimeError(reason)


def filehash(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def install_guards():
    # Only the single-site creation/annihilation signs are used by v0.4.0 fusion.
    # The archived ed module defines helpers and imports only. No launch at import.
    name = Path("v0.3.0/fsdmrg/ed.py")
    if name.exists():
        body = ast.parse(name.read_bytes()).body
        need(all(isinstance(x,(ast.Import,ast.ImportFrom,ast.FunctionDef)) or
                 isinstance(x,ast.Expr) and isinstance(x.value,ast.Constant) for x in body),
             "inspect changed ed module before import")
    import numpy as np
    import scipy.linalg as la
    import scipy.sparse.linalg as sparse
    import fsdmrg
    calls = {"scalar_expectation":0,"gram":0,"forbidden":0}

    def forbidden(*args,**kwargs):
        calls["forbidden"] += 1
        raise RuntimeError("outside N6 DMRG-only gate")

    def scoped(fn,gram):
        def checked(matrix,*args,**kwargs):
            shape = np.shape(matrix)
            if gram:
                if shape not in ((1,1),(2,2)):
                    return forbidden()
                calls["gram"] += 1
            else:
                # AB.measure on a single normalized state is the scalar H/G.
                if shape!=(1,1) or not args or np.shape(args[0])!=(1,1):
                    return forbidden()
                calls["scalar_expectation"] += 1
            return fn(matrix,*args,**kwargs)
        return checked

    if name.exists():
        from fsdmrg import ed
        need(Path(ed.__file__).resolve()==name.resolve(),"unexpected helper module")
        for key in ("sector_states","_entries","matrix","apply_columns","lowest","classify"):
            setattr(ed,key,forbidden)
    for lib in (np.linalg,la,sparse):
        for key in ("eigh","eig","eigvals","eigvalsh","eigs","eigsh","lobpcg"):
            if not hasattr(lib,key):
                continue
            if lib is np.linalg and key=="eigvalsh":
                setattr(lib,key,scoped(getattr(lib,key),True))
            elif lib is la and key=="eigh":
                setattr(lib,key,scoped(getattr(lib,key),False))
            else:
                setattr(lib,key,forbidden)
    from fsdmrg import verify_state
    verify_state.verify = forbidden
    from fsdmrg import paired
    import observe
    for key in ("spin_pair","ab_single","main"):
        setattr(observe,key,forbidden)
    paired.verify = forbidden
    return calls


def make_plan(tag):
    from plans import create,validate
    from policy import read, save
    g = {"small":.86,"warm":.862}[tag]
    create(tag,6,g,parent=None if tag=="small" else "small",sectors_only=True,edge=True,dual_check=True)
    folder = Path(tag)
    template = folder/"template.json"
    (folder/"plan.json").rename(template)
    p = read(template)
    # All roles run sequentially under one four-physical-core allocation.
    p["settings"]["threads"] = p["pair_threads"]
    validate(p)
    save(folder/"plan.json",p)
    save(folder/"locked.json",dict(plan=filehash(folder/"plan.json"),template=filehash(template)))


def run(tag,role):
    from policy import read,save
    import solve14
    lock = read(Path(tag)/"locked.json")
    need(filehash(Path(tag)/"plan.json")==lock["plan"],"changed plan")
    solve14.solve(tag,role)
    r = read(Path(tag)/role/"result.json")
    if role=="pair":
        cuts = [cut for step in r["records"] for cut in step["records"]]
        need(all(c["method"]=="block2-olsen" and len(c["residual"])==2 and
                 max(c["residual"])<=1.e-9 for c in cuts),"noniterative or incomplete pair")
        from spin_dmrg import checkpoint
        from spin_dmrg.sweep import end_sites
        from observe import spin_mean
        history,(rev,frames,x) = checkpoint.restore(Path(tag)/role/"checkpoints",r["identity"],len(r["records"]))
        need(history==r["records"] and not rev,"checkpoint pair history")
        sites = end_sites(6,frames,x,not rev)
        energy = spin_mean(sites,r["identity"]["g"])
        density = spin_mean(sites,0.)
        angular = (spin_mean(sites,0.,8.)-density)/8.
        slope = (energy-density)/r["identity"]["g"]
        observed = dict(energy=energy.tolist(),L2=angular.tolist(),slope=slope.tolist(),C2=[0.,0.])
    else:
        # Restore in a clean driver, reproduce a normalized scalar expectation
        # using the independently built H, P, C2 and L2 operator MPOs.
        from fsdmrg import ab,checkpoint,model
        from fsdmrg.run import op_builders
        from tempfile import TemporaryDirectory
        m = r["identity"]
        with TemporaryDirectory(prefix="n6-recheck-") as tmp:
            d = ab.make_driver(6,*m["sector"],scratch=tmp,n_threads=m["threads"],n_mkl_threads=1,
                               stack_mem=2<<30)
            ket,saved = checkpoint.restore(d,Path(tag)/role/"checkpoints",m,1)
            need(saved["rows"]==r["rows"],"AB history")
            state,_ = d.adjust_mps(d.copy_mps(ket,tag="QA"),dot=1)
            norm = float(d.expectation(state,d.get_identity_mpo(),state))
            need(abs(norm-1)<1.e-8,"AB norm")
            ops = {k:build() for k,build in op_builders(6,m["g"]).items() if k in ("H","L2","C2")}
            ops["P"] = model.pair_interaction(6)
            values = {k:float(d.expectation(state,ab.build_mpo(d,v,name=k),state))/norm for k,v in ops.items()}
            observed = dict(energy=[values["H"]],L2=[values["L2"]],C2=[values["C2"]],slope=[-values["P"]])
    last = r["rows"][-1]
    worst = max(abs(a-b) for k,v in observed.items() for a,b in zip(v,last[k]))
    need(worst<1.e-8 and last["stable"] and last["drift"] is not None,"unstable or changed state")
    save(Path(tag)/role/"reload.json",dict(observed=observed,max_difference=worst))


def combine(tag):
    from stitch import collect
    from policy import save
    report = collect(tag,tag)
    need(report["stable"] and report["labels"] and report["N"]==6 and "same" in report,"unverified point")
    save(Path(tag)/"report.json",report)
    print("POINT",tag,report["point"],flush=True)


if __name__=="__main__":
    nt = int(os.environ["SLURM_CPUS_PER_TASK"])
    cpus = list(map(int,os.environ["DQCP_PINNED"].split(",")))
    need(nt==4 and len(cpus)==nt and set(cpus)==os.sched_getaffinity(0),"pinning")
    os.environ["OMP_PLACES"] = ",".join("{%s}"%cpu for cpu in cpus)
    guarded = install_guards()
    tag,action = sys.argv[1:]
    need(tag in ("small","warm"),"N6 only")
    if action=="plan":
        make_plan(tag)
    elif action in ("pair","current","stress"):
        run(tag,action)
    elif action=="combine":
        combine(tag)
    else:
        raise ValueError("unknown operation")
    need(guarded["forbidden"]==0,"ED attempted")
    modules = {}
    root = Path.cwd().resolve()
    for key,module in list(sys.modules.items()):
        path = getattr(module,"__file__",None)
        if path and Path(path).resolve().is_relative_to(root):
            local = Path(path).resolve().relative_to(root).as_posix()
            modules[local] = filehash(local)
    print("DMRG_ONLY",tag,action,json.dumps(guarded),flush=True)
    with (Path(tag)/("guard-"+action+".json")).open("x") as out:
        json.dump(dict(counters=guarded,modules=modules,cpus=cpus),out,indent=2,sort_keys=True)
