"""Aggregate authenticated blocks and repeat nonlinear operations on each whole-chain deletion."""
from pathlib import Path
import json,sys
import numpy as np
from frontend import analysis,archive,operators
from frontend.statistics import connected

def parts(r,cfg):
    x=r["singlet_one"]
    pairs=np.array(cfg["pairs"])
    early,late=np.searchsorted(np.unique(pairs),pairs).T
    one=x[...,early,:]; adj=x[...,late,:]
    two=r["singlet_two"]
    disc=adj[...,:,None]*one[...,None,:]
    conn=two-disc
    idx=[s[0] for s in operators.widths(cfg["n"])].index("current_J")
    return dict(one=one,late=adj,two=two,disc=disc,conn=conn,j=r["spin"][...,idx],energy=r["energy"][...,0])

def reduce_all(chains,cfg):
    d={}
    w=chains["weight"]
    den=np.r_[w.sum(),w.sum()-w]
    if den.min()<=0:raise RuntimeError("invalid weight total")
    for k,x in chains.items():
        if k=="weight":continue
        y=x.sum(axis=0,keepdims=True)
        d[k]=np.concatenate([y,y-x])/den.reshape((-1,)+(1,)*(x.ndim-1))
    out=parts(d,cfg)
    if np.max(abs(connected(d,cfg)["singlet"]-out["conn"]))>1e-11:
        raise RuntimeError("connected array order")
    return out

def check(folder,registered,solver_sha,blas_sha):
    obj=analysis._load(folder)
    meta,source,sums,series=obj
    if (meta["config"]!=registered["cfg"] or source["input_sha256"]!=registered["input_sha256"]
        or source["run_id"]!=registered["run_id"] or source["binary_sha256"]!=solver_sha
        or source["blas_sha256"]!=blas_sha or meta["arrays"]["rng_state"]!=registered["seed_hash"]):
        raise ValueError("source mismatch")
    path=folder/"logs"/(source["attempt"]+".json")
    log=json.loads(path.read_text())
    if log["status"]!="COMPLETE" or log["exit_code"]!=0 or log["solver"]["resumed"]!=0:
        raise ValueError("restart or incomplete")
    receipt,raw=archive.generation(folder)
    cfg=meta["config"]; length=cfg["block_length"]
    for ib,b in enumerate(analysis.BLOCKS):
        sl=slice(ib*length,(ib+1)*length)
        for k in ("singlet_one","singlet_two","spin","spin_one"):
            x=raw[k][sl]
            weighted=x*raw["weight"][sl].reshape((-1,)+(1,)*(x.ndim-1))
            if not np.all(abs(weighted.sum(0)-sums[b][k])<=2.e-12*(1+abs(weighted).sum(0))):
                raise ValueError("inconsistent trace")
    info=dict(source=source,node=log["node"],max_rss_kib=log["max_rss_kib"],wall_s=log["wall_s"],
              start=log["start"],end=log["end"],cpu_s=log["user_s"]+log["sys_s"],
              solver={k:v for k,v in log["solver"].items() if k!="sampling_profile"})
    raw["energy"]=series["energy"][:,None]
    return obj,info,parts(raw,cfg)

def aggregate(root,plan,report,binary,blas):
    inputs=json.loads((root/"inputs.json").read_text())
    cfg=plan["mc"]
    if len(inputs)!=plan["chains"]:raise ValueError("count mismatch")
    checks=archive.digest(binary),archive.digest(blas)
    data=[]; resources=[]; trace=[]; seen=set()
    for i in range(len(inputs)):
        got,record,x=check(root/"chains"/str(i),inputs[str(i)],*checks)
        if got[0]["config"]!=dict(cfg,chain_id=i,trace=2 if i in plan["trace2_chains"] else cfg["trace"]):
            raise ValueError("plan mismatch")
        fields=set(z.tobytes() for z in got[-1]["field_sha256"])
        if fields.intersection(seen):raise ValueError("field collision across chains")
        seen.update(fields)
        got[0]["config"]=dict(got[0]["config"],trace=cfg["trace"])
        # The only nonphysical difference permitted is optional storage of raw B and G.
        got[0]["arrays"]={k:v for k,v in got[0]["arrays"].items() if k!="integers"}
        data.append(got); resources.append(record); trace.append(x)
    analysis._checked(data)
    w=np.stack([r[3]["weight"] for r in data])
    row={k:np.array([[item[2][b][k] for b in analysis.BLOCKS] for item in data]) for k in data[0][2]["B1"]}
    totals={k:x.sum(axis=1) for k,x in row.items()}
    first=reduce_all(totals,cfg)
    blocks={b:reduce_all({k:x[:,ib] for k,x in row.items()},cfg) for ib,b in enumerate(analysis.BLOCKS)}
    points={k:np.stack([a[k] for a in trace]) for k in ("one","late","two","energy","j")}
    points["weight"]=w
    np.savez(report/"trace.npz",**points)
    np.savez(report/"blocks.npz",**row)
    np.savez(report/"combined.npz",**first)
    np.savez(report/"thirds.npz",**{b+"_"+k:x for b,d in blocks.items() for k,x in d.items()})
    res=dict(chains=len(inputs),measurements=w.size,unique_fields=len(seen),mean_weight=w.mean(),
             kish=analysis._kish(w.ravel()),chain_kish=analysis._kish(w.sum(axis=1)),
             mean_acceptance=np.mean([a[-1]["accept"] for a in data]),resources=resources)
    (report/"meta.json").write_text(json.dumps(res,indent=2,allow_nan=False))
    dest=report/"blind"
    dest.mkdir()
    np.savez(dest/"mc.npz",c=first["conn"][0].real,j=first["j"][0].real,loo_c=first["conn"][1:].real,loo_j=first["j"][1:].real)

if __name__=="__main__":
    inp,plan,report,binary,blas=map(Path,sys.argv[1:])
    aggregate(inp,json.loads(plan.read_text()),report,binary,blas)
