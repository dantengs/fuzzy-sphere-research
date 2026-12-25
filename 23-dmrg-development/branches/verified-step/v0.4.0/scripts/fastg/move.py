"""Warm-start a NEW physical Hamiltonian. The parent checkpoint always keeps its own identity."""
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from policy import ANCHOR, FINE, FIRST, ROLES, anchor, budget, digest, need, read, save


def check_transfer(old, g, e, slope):
    expected = np.array(old["energy"])+(g-old["g"])*np.array(old["slope"])
    err = float(np.max(abs(expected-e)))
    derr = float(np.max(abs(np.array(old["slope"])-slope)))
    need(max(err,derr)<1e-8,"state changed on import")
    return dict(initial_energy=list(e),energy_error=err,slope_error=derr)


def single(folder, identity, cfg, parent, old, scratch, *, caps=None, decide=None, source=None,
           stress_penalty=8., parent_penalty=None, first_threshold=None):
    from fsdmrg import ab, checkpoint, model, paired
    from fsdmrg.run import op_builders
    from fsdmrg.targets import TARGETS_AB
    n,g,role = identity["N"],identity["g"],identity["role"]
    target = TARGETS_AB[role]
    sector = [target[k] for k in ("twos_a","twos_b","two_lz")]
    need(role=="stress" or (stress_penalty==8. and parent_penalty is None),"only T may change penalty")
    need(np.isfinite(stress_penalty) and 0.<stress_penalty<=8., "invalid C2 coefficient")
    lam = stress_penalty if role=="stress" else 0.
    prior_lam = lam if parent_penalty is None else parent_penalty
    seed = cfg["seed"]+(101 if role=="current" else 102)
    ceiling = cfg["adaptive_ceiling"] if "adaptive_ceiling" in cfg else FINE[n]
    if caps is not None:
        cold = parent is None and "adaptive_ceiling" in cfg
        need(decide is not None and len(caps)>0 and caps[0]>0 and
             (cold or (parent is not None and old["M"]<=caps[0])) and
             caps[-1]<=ceiling and all(x<y for x,y in zip(caps,caps[1:])), "invalid bond ladder")
        dims = list(caps)
    else:
        dims = FIRST[n] if parent is None else [FINE[n]]
    if first_threshold is not None:
        need(parent is not None and dims==[old["M"]] and cfg["keep_one"] and
             cfg["threshold"]==1e-14 and first_threshold in (1e-14,1e-10),
             "first-return policy requires a verified equal-cap warm start")
        identity["first_threshold"]=first_threshold
    if source is not None:
        # Verify provenance against the *parent's* immutable upstream source list.
        identity["upstream"] = digest(source)
    identity.update(M=dims,sector=sector,penalty=lam,seed=seed)
    d = ab.make_driver(n,*sector,scratch=scratch,n_threads=cfg["threads"],
                       n_mkl_threads=1,stack_mem=cfg["stack_gib"]<<30)
    d.bw.b.Random.rand_seed(seed)
    ops = {k:b() for k,b in op_builders(n,g).items() if k in ("H","C2","L2")}
    ops["P"] = model.pair_interaction(n)
    if lam:
        ops["aux"] = ops["H"]+ops["C2"].scaled(lam)
    mpo = {k:ab.build_mpo(d,x,name=k) for k,x in ops.items()}
    aux = mpo.pop("aux",mpo["H"])
    mpo["G"] = d.get_identity_mpo()

    def measure():
        r = paired.measure(d,ket,mpo,n,g,current=True,penalties={},final=False)
        need(r["gram_error"]<1e-8,"bad norm")
        slope = -r["matrices"]["P"][0][0]/r["matrices"]["G"][0][0]
        return dict(g=g,energy=r["energies"],slope=[slope],L2=r["L2"],C2=r["C2"],
                    norm_error=r["gram_error"],aux=r["energies"][0]+lam*r["C2"][0])

    transfer = None
    if parent is None:
        ket = d.get_random_mps(tag="KET",bond_dim=dims[0],nroots=1,full_fci=cfg["full_fci"],dot=2)
    else:
        meta = read(parent/"result.json")
        prior = meta["identity"]
        need(prior["role"]==role and prior["sector"]==sector and prior["penalty"]==prior_lam and
             prior["source"]==identity.get("upstream",identity["source"]) and prior["N"]==n and prior["g"]==old["g"]
             and meta["rows"][-1]==old, "wrong parent")
        ket, rec = checkpoint.restore(d,parent/"checkpoints",prior,1)
        need(ket is not None and rec["rows"]==meta["rows"] and ket.dot==2,"wrong AB state")
        measured = measure()
        transfer = check_transfer(old,g,measured["energy"],measured["slope"])
        need(max(abs(old[k][0]-measured[k][0]) for k in ("L2","C2")) < 1e-8, "label transfer")
    rows = []
    for idx,m in enumerate(dims):
        previous = None
        for attempt in range(3):
            if attempt==0 and m!= (old or {}).get("M"):
                noises = cfg["noises"] if idx==0 and parent is None else [cfg["later_noise"],0.]
            else:
                noises = [0.,0.]
            d.bw.b.Random.rand_seed(seed+100*idx+10+attempt)
            t = perf_counter()
            options = cfg
            if first_threshold is not None and not rows:
                need(not any(noises),"warm threshold requires zero noise")
                options = dict(cfg,threshold=first_threshold)
            solver = paired.sweep(d,ket,aux,options,m,noises)
            dmrg_s = perf_counter()-t
            need(len(solver.energies)==2 and len(solver.discarded_weights)==2,"missing sweep")
            t = perf_counter()
            row = measure()
            if first_threshold is not None:
                row["threshold"] = options["threshold"]
            drift = None if previous is None else abs(row["energy"][0]-previous)
            previous = row["energy"][0]
            limit = (5e-5*(ceiling/m)**2 if "adaptive_ceiling" in cfg else budget(n,m))
            row.update(M=m,actual=int(ket.info.get_max_bond_dimension()),sweeps=2*(attempt+1),
                       dmrg_s=dmrg_s,measure_s=perf_counter()-t,drift=drift,budget=limit,
                       stable=drift is not None and drift <= limit,noise=noises,
                       discarded=list(solver.discarded_weights),aux_min=[list(s) for s in solver.energies])
            d._dmrg = None
            del solver
            if decide is not None:
                row["action"] = decide(row, old, rows)
                need(row["action"] in ("repeat","raise","finish","unresolved"), "unknown decision")
            rows.append(row)
            checkpoint.save(d,ket,folder/"checkpoints",identity,dict(rows=rows))
            print("BATCH",role,m,row["sweeps"],previous,drift,row["stable"],flush=True)
            if decide is not None:
                if row["action"] in ("finish","unresolved"):
                    return dict(rows=rows,transfer=transfer)
                if row["action"]=="raise":
                    break
                need(attempt<2, "decision did not terminate this rung")
            elif row["stable"]:
                break
    return dict(rows=rows,transfer=transfer)


def doublet(folder, identity, spec, parent, old):
    from env_batch.benchmark import Batch
    from observe import spin_mean
    from spin_dmrg import checkpoint, expand, sweep
    n,g = identity["N"],identity["g"]
    data = read(parent/"result.json")
    prior,records = data["identity"],data["records"]
    need(prior["g"]==old["g"] and prior["N"]==n and old["M"]==spec["cap"],"wrong pair parent")
    if identity["phase"]=="b":
        need(prior==spec,"wrong anchor")
    else:
        need(data["rows"][-1]==old and prior["source"]==identity.get("upstream",identity["source"]),
             "wrong previous pair")
    hist,state = checkpoint.restore(parent/"checkpoints",prior)
    need(hist==records,"wrong doublet history")
    identity.update(M=spec["cap"],seed=spec["seed"],penalty=spec["penalty"])
    def measure(state):
        rev,frames,x = state
        sites = sweep.end_sites(n,frames,x,not rev)
        e = spin_mean(sites,g)
        density = spin_mean(sites,0.)
        l2 = (spin_mean(sites,0.,spec["penalty"])-density)/spec["penalty"]
        return e,(e-density)/g,l2

    e,s,l = measure(state)
    transfer = check_transfer(old,g,e,s)
    need(np.max(abs(l-old["L2"]))<1e-8,"angular transfer")
    batch = Batch()
    expand.grow = sweep.grow = batch.grow
    solver = sweep.Sweeps(n,g,spec["threads"],spec["seed"],spec["init"],spec["extra"],state=state,
                          space=spec["space"],strategy=spec["strategy"],krylov=spec["krylov"],
                          tol=spec["threshold"],filled=spec["filled"])
    del state
    history = []
    for _ in range(2):
        step = solver.sweep(spec["cap"])
        need(len(step["records"])==n-1 and all(max(r["residual"])<=spec["threshold"]
                                                  for r in step["records"]), "failed local doublet")
        history.append(step)
        checkpoint.save(folder/"checkpoints",identity,history,solver.state())
    start = perf_counter()
    e,s,l = measure(solver.state())
    aux = e+spec["penalty"]*l
    need(e[0]<e[1] and max(abs(aux-history[-1]["aux"]))<1e-8,"doublet identity or H")
    # Spin(5) singlet is hard-coded by the representation. No independent C2 measurement here.
    row = dict(g=g,energy=e.tolist(),slope=s.tolist(),L2=l.tolist(),C2=[0.,0.],aux=float(sum(aux)),
               M=spec["cap"],sweeps=2,dmrg_s=sum(t["elapsed"] for t in history),
               measure_s=perf_counter()-start,drift=None,stable=False)
    return dict(rows=[row],transfer=transfer,records=history)


def main(n,phase,role):
    need(n in ANCHOR and phase in ("a","b","c") and role in ROLES and
         (phase!="a" or role!="pair"),"scope")
    start = perf_counter()
    cfg, source, pair, _, _ = anchor(n)
    nt = int(os.environ["SLURM_CPUS_PER_TASK"])
    need(nt==(pair["identity"]["threads"] if role=="pair" else cfg["threads"]), "resource mismatch")
    base = Path(f"n{n}")
    folder = base/phase/role
    folder.mkdir()
    parent = None
    old = None
    identity = dict(N=n,role=role,phase=phase,source=digest("inputs.sha256"),threads=nt,
                    job=os.environ["SLURM_JOB_ID"],anchor=digest(source.parent/"schedule.json"))
    if phase=="a":
        g = ANCHOR[n]
    else:
        previous = base/chr(ord(phase)-1)
        report = read(previous/"report.json")
        need(report["N"]==n and report["next_g"] is not None and
             all(digest(k)==v for k,v in report["inputs"].items()), "not an active parent")
        old = report["rows"][ROLES.index(role)]
        g = report["next_g"]
        parent = source if role=="pair" and phase=="b" else previous/role
        manifest = sorted((parent/"checkpoints").glob("generation_*/manifest.json"))[-1]
        identity.update(parent=str(parent),parent_digest=digest(manifest),plan=digest(previous/"report.json"))
    identity["g"] = g
    with TemporaryDirectory(prefix="fastg-") as temp:
        data = (doublet(folder,identity,pair["identity"],parent,old) if role=="pair" else
                single(folder,identity,cfg,parent,old,temp))
    if parent:
        need(digest(manifest)==identity["parent_digest"],"mutated parent")
    save(folder/"result.json",dict(data,identity=identity,elapsed=perf_counter()-start))
    print("MOVEMENT",role,n,g,data["rows"][-1]["energy"],data["transfer"],flush=True)


if __name__=="__main__":
    main(int(sys.argv[1]),*sys.argv[2:])
