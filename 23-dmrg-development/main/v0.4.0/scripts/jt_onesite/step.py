"""An isolated AB single-root return, or an independent same-generation QR check."""
from time import perf_counter
START = perf_counter()

from collections import Counter
from functools import partial
from importlib.metadata import version
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from policy import (G,INDEX,MODES,PHASES,ROLES,TOL,WARM,diff,digest,need,parent,read,
                    order,save,settings,transfer)
from worker import forbidden,imports,setup
from warm import AB,published


def support(ket):
    """Use only the canonical side. Keep J right charges as right charges."""
    from fsdmrg.verify_state import _label
    ket.info.load_mutable()
    side = "right" if ket.center==0 else "left"
    need(ket.center in (0,ket.n_sites-ket.dot),"not at a boundary")
    blocks = ket.info.right_dims if side=="right" else ket.info.left_dims
    cuts = {}
    # Exclude cuts through the active two-site center in all comparisons.
    for cut in range(2,ket.n_sites-1):
        sector = blocks[cut]
        ranks = {",".join(map(str,_label(sector.quanta[j]))):int(sector.n_states[j])
                 for j in range(sector.n) if sector.n_states[j]>0}
        need(ranks and sum(ranks.values())==sector.n_states_total,"inconsistent support")
        cuts[str(cut)] = ranks
    return dict(side=side,cuts=cuts)


def resume(d,out,ident,number):
    from fsdmrg import checkpoint
    prev = read(out/("first.json" if number==1 else "strict.json"))
    need(prev["identity"]==ident and prev["manifest"]==published(out,number),"wrong generation")
    ket,record = checkpoint.restore(d,out/"checkpoints",ident,1)
    need(ket is not None and record==prev["progress"] and ket.dot==2 and
         support(ket)==prev["after_support"],"wrong restored state or charge support")
    return ket,record


def restore(d,p,n,role):
    from fsdmrg import checkpoint
    seal,cp,meta = parent(n,role)
    need(seal==p,"parent metadata changed")
    ket,progress = checkpoint.restore(d,cp,meta["identity"],1)
    need(ket is not None and progress==meta["progress"] and ket.dot==2 and
         checkpoint._state(d,ket)==meta["state"],"fallback to unexpected parent")
    return ket


def observe(engine):
    t = perf_counter()
    row = AB.measure(engine)
    need(abs(row["norm"]-1)<TOL,"non-unit norm")
    return row,perf_counter()-t


def evolve(d,ident,out,phase):
    from fsdmrg import ab,checkpoint,model,paired
    from fsdmrg.run import op_builders
    n,g,role,p = ident["N"],ident["g"],ident["role"],ident["parent"]
    idx = PHASES.index(phase)
    dot = int(ident["mode"][idx])
    cfg = settings(p["cfg"],mode=ident["mode"],index=idx)
    ops = {k:b() for k,b in op_builders(n,g).items() if k in ("H","L2","C2")}
    ops["P"] = model.pair_interaction(n)
    mpo = {k:ab.build_mpo(d,op,name=k) for k,op in ops.items()}
    mpo["G"] = d.get_identity_mpo()
    aux = (mpo["H"] if role=="j" else
           ab.build_mpo(d,ops["H"]+ops["C2"].scaled(ident["penalty_C2"]),name="aux"))
    t = perf_counter()
    if idx:
        ket,prev = resume(d,out,ident,1)
    else:
        ket = restore(d,p,n,role)
    before = support(ket)
    load_s = perf_counter()-t
    engine = SimpleNamespace(d=d,ops=mpo,ket=ket)
    initial,initial_s = observe(engine)
    delta = diff(initial,prev["final"]) if idx else transfer(p,initial,g)
    need(all(abs(v)<TOL for v in delta.values()),"fixed-state check failed")
    print("START_STATE",phase,initial,delta)

    start = ket.center
    t = perf_counter()
    hint = None
    if dot==1:
        ket,hint = d.adjust_mps(ket,dot=1)
        # In pyblock2 0.5.4 the L...LC transition advances the center to
        # the final site and can return True. paired.sweep uses center==0.
        print("EDGE",start,ket.center,"HINT",hint,"SOLVE_FORWARD",ket.center==0)
        need(support(ket)==before,"conversion changed charge support")
    convert_in_s = perf_counter()-t
    need(ket.dot==dot and ket.center==(0 if start==0 else ket.n_sites-dot),"wrong update type")
    seed = p["seed"]+idx*100+10
    d.bw.b.Random.rand_seed(seed)
    t = perf_counter()
    step = paired.sweep(d,ket,aux,cfg,p["M"],[0.,0.])
    dmrg_s = perf_counter()-t
    mask = int(d.bw.b.TruncationTypes.KeepOne)
    need(bool(int(step.trunc_type)&mask)==cfg["keep_one"],"wrong native truncation mode")
    print("TRUNCATION",phase,int(step.trunc_type),mask)
    loss,ritz = list(step.discarded_weights),[list(e) for e in step.energies]
    center = ket.center
    actual = int(ket.info.get_max_bond_dimension())
    need(len(ritz)==len(loss)==2 and all(len(e)==1 for e in ritz) and
         center==(0 if start==0 else ket.n_sites-dot) and step.me.dot==ket.dot==dot,
         "incomplete single-root round trip")
    d._dmrg = None
    del step
    t = perf_counter()
    if dot==1:
        ket,_ = d.adjust_mps(ket,dot=2)
    convert_out_s = perf_counter()-t
    need(ket.dot==2 and ket.center==start,"wrong published center")
    engine.ket = ket
    after = support(ket)
    final,measure_s = observe(engine)
    progress = dict(phase=phase,index=idx,dot=dot,seed=seed,start=start,center=center,
                    conversion_hint=hint,solve_forward=start==0,
                    cap=p["M"],actual=actual,cfg=cfg,loss=loss,ritz=ritz,
                    initial=initial,difference=delta,final=final)
    t = perf_counter()
    checkpoint.save(d,ket,out/"checkpoints",ident,progress)
    manifest = published(out,idx+1)
    checkpoint_s = perf_counter()-t
    need(parent(n,role)[0]==p,"parent changed")
    result = dict(identity=ident,progress=progress,manifest=manifest,
                  before_support=before,after_support=after,dmrg_s=dmrg_s,load_s=load_s,
                  convert_in_s=convert_in_s,convert_out_s=convert_out_s,initial_s=initial_s,
                  measure_s=measure_s,checkpoint_s=checkpoint_s,elapsed_s=perf_counter()-START)
    save(out/(phase+".json"),result)
    print("END_STATE",phase,final,"DMRG",dmrg_s,"DOT",dot,"CENTER",start,center)


def verify(d,ident,out):
    from fsdmrg import verify_reduced as qr
    from spin_dmrg import charged_verify,jt_verify,stream_verify
    from tools.verify_join import native_form
    ket,record = resume(d,out,ident,2)
    target = (2*ident["N"],*ident["sector"])
    states = [qr._state(d,ket,"CHECK",target)]
    load_s = perf_counter()-START
    stats = Counter()
    form = native_form(stream_verify._form,stats,True,None)
    columns = partial(jt_verify.columns,append=partial(jt_verify.packed_append,form=form))
    val = charged_verify.check(d,states,target,ident["g"],columns=columns,pair=True)
    val["slope"] = -val["P"]
    delta = diff(dict(E=val["H"],**val),record["final"])
    result = dict(identity=ident,manifest=published(out,2),generation=2,target=target,stats=stats,
                  measured=val,difference=delta,load_s=load_s,elapsed_s=perf_counter()-START)
    save(out/"check.json",result)
    print("CHECK",delta)
    need(stats["L_products"] and stats["R_products"] and all(abs(v)<TOL for v in delta.values()),
         "independent verification failed")


def verify_means(d,ident,out):
    from scalar import read_means
    ket,record = resume(d,out,ident,2)
    target = (2*ident["N"],*ident["sector"])
    times = dict(load_s=perf_counter()-START)
    val,before,after = read_means(d,ket,target,ident["N"],ident["g"],times)
    val["slope"] = -val["P"]
    delta = diff(dict(E=val["H"],**val),record["final"])
    need(all(abs(x)<TOL for x in delta.values()),"independent readout failed")
    result = dict(identity=ident,manifest=published(out,2),generation=2,target=target,times=times,
                  measured=val,difference=delta,before=before,after=after,elapsed_s=perf_counter()-START)
    save(out/"check.json",result)
    print("CHECK_MEANS",delta)


def main(n,run,phase):
    role,mode = run[0],run[1:]
    rev = read("revision.json")
    runs = order(n,rev.get("group","onesite"))
    need(run in runs and rev.get("runs",runs)==runs and phase in PHASES,"unregistered run")
    p = read(INDEX)[str(n)][role]
    snapshot = Path("snapshot").resolve()
    checking = phase=="check"
    means = checking and rev.get("group")=="combined" and mode=="22r"
    kind = "check" if checking else "solve"
    nt = setup(snapshot,n,"ab",kind)
    from pyblock2.driver.core import DMRGDriver
    from fsdmrg import ab,verify_state
    DMRGDriver.get_random_mps = verify_state._expand = forbidden
    if checking:
        DMRGDriver.dmrg = forbidden
    else:
        original = DMRGDriver.dmrg
        cfg = settings(p["cfg"],mode,PHASES.index(phase))
        def guarded(self,mpo,ket,**kw):
            need(kw.get("proj_mpss") is None and kw.get("proj_weights") is None and
                 kw["n_sweeps"]==(-1 if cfg["keep_one"] else 2) and
                 kw["thrds"]==[cfg["threshold"]]*2 and kw["noises"]==[0.,0.] and
                 getattr(ket,"nroots",1)==1,"unexpected solve mode")
            return original(self,mpo,ket,**kw)
        DMRGDriver.dmrg = guarded
    need(rev["N"]==n and version("block2")=="0.5.4","unknown size or block2")
    out = Path("runs")/run
    if phase=="first":
        out.mkdir()
    sector,penalty,_,_ = ROLES[role]
    ident = dict(problem="jt-ab-onesite-v1",N=n,g=G[n],role=role,mode=mode,nroots=1,
                 sector=sector,penalty_C2=penalty,parent=p,source=digest("inputs.sha256"),
                 revision=rev["sha"],threads=nt,job=os.environ["SLURM_JOB_ID"])
    with TemporaryDirectory(prefix="jt-one-") as tmp:
        d = ab.make_driver(n,*sector,scratch=tmp,n_threads=nt,n_mkl_threads=1,
                           stack_mem=(1 if checking and not means else {6:1,8:3,10:8}[n])<<30)
        if means:
            verify_means(d,ident,out)
        elif checking:
            verify(d,ident,out)
        else:
            evolve(d,ident,out,phase)
    for name in ("worker","warm","design"):
        need(Path(sys.modules[name].__file__).resolve()==WARM/(name+".py"),"wrong adapter")
    if means:
        from scalar import attested
        loaded = attested(snapshot,"ab")
    else:
        loaded = imports(snapshot,kind,"ab")
    save(out/(phase+"-imports.json"),loaded)
    print("VERIFIED",n,run,phase)


if __name__=="__main__":
    main(int(sys.argv[1]),*sys.argv[2:])
