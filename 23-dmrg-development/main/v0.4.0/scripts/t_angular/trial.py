"""Short, single-root comparisons. Never read production states or choose a winner by ED."""
import json
import os
from pathlib import Path
import sys
import tempfile
from time import perf_counter

from fsdmrg import ab, checkpoint, paired
from fsdmrg.run import op_builders
from fsdmrg.targets import TARGETS_AB
from match import digest, need

CASES = {6:(.8614354464649371,32,256), 8:(.8903705662882018,96,384)}
BATCHES = {"base":(8.,0.,0.,1), "soft":(2.,0.,0.,1), "angular":(8.,.05,0.,1),
           "both":(2.,.05,0.,1), "noise":(8.,0.,1e-7,1), "raise":(8.,0.,0.,2)}


def operator(ops,lam,eta):
    """Use L² without its constant shift in the solver; account for it explicitly in reports."""
    aux = ops["H"]+ops["C2"].scaled(lam)
    if eta:
        aux = aux + ops["L2"].scaled(eta)
    return aux


def run(n,variant,scratch,*,origin=None,options=None,cold=None):
    g,low,high = CASES[n]
    seed = 1200702+n*10000+102
    threads = int(os.environ["SLURM_CPUS_PER_TASK"])
    spec = TARGETS_AB["stress"]
    sector = [spec[k] for k in ("twos_a","twos_b","two_lz")]
    need(sector==[0,0,4] and 1<=threads<=4,"wrong sector or resources")
    cfg = dict(keep_one=True,full_fci=False,lowmem_noise=True,threshold=1e-14,subspace=16)
    ident = dict(source=digest("inputs.sha256"),N=n,g=g,seed=seed,threads=threads,
                 M=low,high=high,sector=sector,config=cfg,target="stress",lam=8.,eta=0.)
    folder = Path("trial-"+os.environ["SLURM_JOB_ID"])
    prior = origin or folder
    cp = prior/"parent"
    new_source = ident["source"]
    if origin:
        need(variant!="start" and options is not None,"missing intervention")
        ident["source"] = digest(origin.parent/"inputs.sha256")
    d = ab.make_driver(n,*sector,scratch=scratch,n_threads=threads,n_mkl_threads=1,
                       stack_mem=(1 if n==6 else 3)<<30)
    d.bw.b.Random.rand_seed(seed)
    ops = {k:build() for k,build in op_builders(n,g).items() if k in ("H","L2","C2")}
    mpo = {k:ab.build_mpo(d,op,name=k) for k,op in ops.items()}
    mpo["G"] = d.get_identity_mpo()
    gates,cache = {},{}
    def get(lam,eta):
        name = "penalty"+("half" if lam==.5 else str(int(lam)))+"w"+str(round(100*eta))
        if name not in cache:
            t = perf_counter()
            mo,info = ab.build_mpo(d,operator(ops,lam,eta),name=name,return_report=True)
            gates[name] = dict(gate=info,elapsed=perf_counter()-t)
            cache[name] = mo
        return cache[name]

    def measure():
        r = paired.measure(d,ket,mpo,n,g,current=True,penalties={},final=False)
        need(r["gram_error"]<1e-8 and r["L2"][0]>=6-1e-8 and r["C2"][0]>=-1e-8,
             "bad norm or forbidden expectation")
        return dict(energy=r["energies"][0],L2=r["L2"][0],C2=r["C2"][0],norm_error=r["gram_error"])

    def batch(idx,lam,eta,M,noise,space=16,threshold=1e-14):
        aux = get(lam,eta)
        d.bw.b.Random.rand_seed(seed+100*idx+10)
        t = perf_counter()
        solver = paired.sweep(d,ket,aux,dict(cfg,subspace=space,threshold=threshold),M,noise)
        dt = perf_counter()-t
        data = dict(dw=list(solver.discarded_weights),ritz=[list(s) for s in solver.energies])
        d._dmrg = None
        del solver
        t = perf_counter()
        row = measure()
        tm = perf_counter()-t
        need(len(data["dw"])==len(data["ritz"])==2,"incomplete round")
        penalized = row["energy"]+lam*row["C2"]+eta*row["L2"]
        row.update(**data,idx=idx,M=M,actual=int(ket.info.get_max_bond_dimension()),threshold=threshold,
                   lam=lam,eta=eta,noise=noise,space=space,aux=penalized,shifted=penalized-6*eta,
                   dmrg_s=dt,measure_s=tm)
        print("TRIAL",n,variant,idx,row,flush=True)
        return row

    get(8.,0.)
    manifest = cp/"generation_00000001/manifest.json"
    initial_files = None
    if cold is not None:
        need(cold in (8.,2.,1.,.5) and origin is None,"invalid cold start")
        d.bw.b.Random.rand_seed(seed)
        ket = d.get_random_mps(tag="KET",bond_dim=low,nroots=1,full_fci=False,dot=2)
        cp = folder/(variant+"-initial")
        checkpoint.save(d,ket,cp,ident,dict(initial=True))
        manifest = cp/"generation_00000001/manifest.json"
        sha = digest(manifest)
        initial_files = json.loads(manifest.read_text())["files"]
        parent = batch(0,cold,0.,low,[1e-5,1e-6])
        checkpoint.save(d,ket,folder/variant,dict(ident,variant=variant,cold=cold),dict(rows=[parent]))
        rows = [batch(1,cold,0.,low,[0.,0.])]
        checkpoint.save(d,ket,folder/variant,dict(ident,variant=variant,cold=cold),dict(rows=[parent,*rows]))
        rows.append(batch(2,8.,0.,high,[0.,0.]))
        checkpoint.save(d,ket,folder/variant,dict(ident,variant=variant,cold=cold),dict(rows=[parent,*rows]))
        need(digest(manifest)==sha,"changed initial state")
        delta = None
    elif variant=="start":
        need(not cp.exists(),"stale parent")
        ket = d.get_random_mps(tag="KET",bond_dim=low,nroots=1,full_fci=False,dot=2)
        parent = batch(0,8.,0.,low,[1e-5,1e-6])
        checkpoint.save(d,ket,cp,ident,dict(parent=parent))
        sha = digest(manifest)
        rows,delta = [],None
    else:
        ref = json.loads((prior/"start.json").read_text())
        sha = ref["parent_sha"]
        need(ref["identity"]==ident and digest(manifest)==sha,"wrong parent")
        ket,history = checkpoint.restore(d,cp,ident,1)
        parent = history["parent"]
        observed = measure()
        delta = max(abs(observed[k]-parent[k]) for k in ("energy","L2","C2"))
        need(parent==ref["parent"] and delta<1e-8,"changed parent state")
        threshold = 1e-14
        if options is None:
            lam,eta,add,factor = BATCHES[variant]
            cap,space = low*factor,16
        else:
            lam,eta,add,cap,space,threshold = options
        rows = [batch(1,lam,eta,cap,[add,0.],space,threshold),batch(2,8.,0.,high,[0.,0.])]
        need(digest(manifest)==sha,"modified parent")
        identity = dict(ident,variant=variant,stage_source=new_source,parent=sha)
        checkpoint.save(d,ket,folder/variant,identity,dict(rows=rows))
    with (folder/(variant+".json")).open("x") as f:
        json.dump(dict(identity=ident,stage_source=new_source,variant=variant,parent=parent,parent_sha=sha,
                       restore_delta=delta,initial_files=initial_files,rows=rows,gates=gates),
                  f,allow_nan=False,indent=1)


if __name__=="__main__":
    with tempfile.TemporaryDirectory(prefix="trial-") as work:
        run(int(sys.argv[1]),sys.argv[2],work)
