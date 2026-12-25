"""Adapt the two cold T checkpoint schemas to a new coupling, without reusing environments."""
from collections import Counter
from functools import partial
from time import perf_counter

from design import G, LIMIT, TOL, digest, need, read, save


def published(out,number):
    path = out/"checkpoints"/f"generation_{number:08d}"
    manifest = digest(path/"manifest.json")
    need((path/"COMPLETE").read_text("ascii")==manifest,"incomplete generation")
    return manifest


def ab_state(d,cp,meta):
    from fsdmrg import checkpoint
    ket,progress = checkpoint.restore(d,cp,meta["identity"],1)
    need(ket is not None and ket.dot==2 and progress["earlier"]==meta["rows"][:-1] and
         progress["index"]==meta["rows"][-1]["index"],"AB fell back to another generation")
    return ket


def spin_state(cp,meta):
    from spin_dmrg import checkpoint
    history,state = checkpoint.restore(cp,meta["identity"],len(meta["rows"]))
    need(not state[0] and history==read(cp.parent/"sweeps.json") and
         len(history)==meta["rows"][-1]["sweeps"],"unexpected Spin state or history")
    return state


class AB:
    """Same two-site sweep, noise and copy-before-measurement rules as the cold trial."""
    def __init__(self,identity,tmp,folder,meta):
        from fsdmrg import ab,model
        from fsdmrg.run import op_builders
        self.identity = identity
        self.cap = identity["settings"]["caps"][0]
        identity["config"] = meta["identity"]["config"]
        n,g = identity["N"],identity["g"]
        self.d = d = ab.make_driver(n,*identity["sector"],scratch=tmp,n_threads=identity["threads"],
                                    n_mkl_threads=1,stack_mem={6:1,8:3,10:8}[n]<<30)
        ops = {k:b() for k,b in op_builders(n,g).items() if k in ("H","C2","L2")}
        ops["P"] = model.pair_interaction(n)
        self.ops = {k:ab.build_mpo(d,op,name=k) for k,op in ops.items()}
        self.ops["G"] = d.get_identity_mpo()
        self.aux = ab.build_mpo(d,ops["H"]+ops["C2"].scaled(8.),name="aux")
        self.ket = ab_state(d,folder/"cp",meta)

    def measure(self):
        from fsdmrg import paired
        v = self.d.copy_mps(self.ket,tag="JJ")
        self.d.adjust_mps(v,dot=1)
        m = {k:float(paired.matrix(self.d,[v],op)[0,0]) for k,op in self.ops.items()}
        norm = m["G"]
        return dict(E=m["H"]/norm,slope=-m["P"]/norm,L2=m["L2"]/norm,C2=m["C2"]/norm,norm=norm)

    def round(self,i):
        from fsdmrg import paired
        d = self.d
        start = self.ket.center
        seed = self.identity["seed"]+100*i+10
        d.bw.b.Random.rand_seed(seed)
        step = paired.sweep(d,self.ket,self.aux,self.identity["config"],self.cap,[0.,0.])
        result = dict(loss=list(step.discarded_weights),ritz=[list(s) for s in step.energies],
                      actual=int(self.ket.info.get_max_bond_dimension()),seed=seed,
                      center=[start,self.ket.center])
        need(len(result["loss"])==len(result["ritz"])==2 and self.ket.center==start,
             "incomplete AB pair")
        d._dmrg = None
        return result

    def publish(self,out,rows):
        from fsdmrg import checkpoint
        checkpoint.save(self.d,self.ket,out/"checkpoints",self.identity,dict(index=len(rows),earlier=rows))
        return published(out,len(rows)+1)


def left_edge(run,h,live=False):
    """Left-ending one-root version of the frozen spin5_t.run.edge observable."""
    from spin_dmrg import sweep as s
    from scripts.calibration_speed.boundary import _edge
    need(not run.rev and run.single==(0,0,0,-4),"expected left T boundary")
    n = run.N
    if live:
        need(h is run.models[0],"cannot reuse another operator")
        left,right = run.blocks[0][0],run.blocks[2][0]
    else:
        left,right = s.Block(),s.boundary(run.single)
        for k in range(n-1,1,-1):
            frame = run.frames[k]
            paths,dims = s.layout(right.dims,k,n,frame)
            right = s.grow(right,h,k,True,paths,dims,frames=frame)
    al,dl = _edge(left.dims,0,n,set(run.x))
    ar,dr = _edge(right.dims,1,n,{s.partner(q,n) for q in run.x})
    L = s.grow(left,h,0,False,al,dl)
    R = s.grow(right,h,1,True,ar,dr)
    plan,_ = s.prepare(h,1,L,R,run.threads)
    need(set(plan.sizes)==set(run.x),"incomplete edge")
    v, = s.pack(plan,run.x)
    norm = float(v@v)
    need(abs(norm-1)<TOL,"bad Spin norm")
    return float((v@plan.apply(v))/norm+h.shift),norm


class Spin:
    def __init__(self,identity,tmp,folder,meta):
        from env_batch.benchmark import Batch
        from spin_dmrg import sweep,expand
        batch = Batch()
        sweep.grow = expand.grow = batch.grow
        self.identity = identity
        prior = meta["identity"]
        for key in ("tol","space","single"):
            identity[key] = prior[key]
        self.cap = identity["settings"]["caps"][0]
        n,g = identity["N"],identity["g"]
        state = spin_state(folder/"cp",meta)
        self.run = sweep.Sweeps(n,g,identity["threads"],identity["seed"],self.cap,
                                identity["settings"]["extra"],tol=prior["tol"],space=prior["space"],
                                state=state,single=tuple(identity["single"]))
        self.angular,self.density = sweep.Model(n,None,1.),sweep.Model(n,0.,0.)
        self.history = []

    def measure(self):
        run = self.run
        e,norm = left_edge(run,run.models[0],True)
        l2,_ = left_edge(run,self.angular)
        e0,_ = left_edge(run,self.density)
        if self.history:
            need(abs(e-self.history[-1]["aux"][0])<TOL,"physical edge differs from last solve")
        return dict(E=e,slope=(e-e0)/self.identity["g"],L2=l2,C2=0.,norm=norm)

    def round(self,i):
        cuts = self.identity["settings"]["expanded_cuts"]
        pair = [self.run.sweep(self.cap,expanded_cuts=cuts) for _ in range(2)]
        records = [r for s in pair for r in s["records"]]
        need(not self.run.rev and [s["direction"] for s in pair]==["right","left"]
             and all(len(s["records"])==self.run.N-1 for s in pair) and
             all(r["method"] in ("scalar","block2-olsen") and
                 bool(r["expansion"])==(r["k"] in cuts) for r in records),"bad Spin pair")
        self.history.extend(pair)
        parts = {k:sum(r[k] for r in records) for k in ("env","setup","solve","napply")}
        return dict(loss=[max(r["loss"][0] for r in s["records"] if "loss" in r) for s in pair],
                    ritz=[s["aux"] for s in pair],actual=max(r.get("used",0) for r in records),
                    local_resid=max(r["residual"][0] for r in records),**parts)

    def publish(self,out,rows):
        from spin_dmrg import checkpoint
        checkpoint.save(out/"checkpoints",self.identity,self.history,self.run.state())
        return published(out,len(rows)+1)


def verify(n,method,nt,tmp,out):
    """Original four scalar MPOs, no optimization, on the saved second return."""
    from fsdmrg import ab,verify_reduced as qr
    from spin_dmrg import charged_verify,jt_verify,stream_verify
    from tools.verify_join import native_form
    meta = read(out/"result.json")
    ident = meta["identity"]
    row = meta["rows"][-1]
    need(ident["N"]==n and ident["g"]==G[n] and ident["settings"]["algo"]==method
         and ident["source"]==digest("inputs.sha256") and ident["threads"]==nt
         and len(meta["rows"])==2 and row["sweeps"]==4 and row==read(out/"step-1.json")
         and row["manifest"]==published(out,2),"unrecognized endpoint")
    spin = method=="spin"
    target = (2*n,0,0,-4 if spin else 4)
    t = perf_counter()
    d = ab.make_driver(n,*target[1:],scratch=tmp,n_threads=nt,n_mkl_threads=1,stack_mem=1<<30)
    if spin:
        _,frames,x = spin_state(out/"checkpoints",meta)
        states,actual = charged_verify.state(n,frames,x,tuple(ident["single"]),reflect=True)
        need(actual==target,"wrong reflected sector")
    else:
        ket = ab_state(d,out/"checkpoints",meta)
        states = [qr._state(d,ket,"CHECK",target)]
    load = perf_counter()-t
    stats = Counter()
    form = native_form(stream_verify._form,stats,True,None)
    columns = partial(jt_verify.columns,append=partial(jt_verify.packed_append,form=form))
    val = charged_verify.check(d,states,target,G[n],columns=columns,pair=True)
    val["slope"] = -val["P"]
    diff = {k:val["H" if k=="E" else k]-row[k] for k in LIMIT}
    result = dict(N=n,method=method,g=G[n],target=target,reflected=spin,generation=2,
                  manifest=published(out,2),load_s=load,elapsed=perf_counter()-t,
                  stats=stats,measured=val,difference=diff,round=row)
    save(out/"check.json",result)
    print("CHECK",method,diff)
    need(result["manifest"]==row["manifest"] and stats["L_products"] and stats["R_products"]
         and all(abs(d)<TOL for d in diff.values()),"readback failed")
