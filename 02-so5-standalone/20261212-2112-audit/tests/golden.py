"""Generate a reusable, unnormalised oracle from the self-contained v2 snapshot."""
from collections import defaultdict
from pathlib import Path
import argparse
import json
import os
import sys
import time
import numpy as np

from frontend.archive import digest, identity, write_json
from frontend.config import validate
from frontend.rng import words
from frontend.operators import widths
from reference.dqcp_v2 import propagator, sampler, correlators, stabilization, model
from reference.dqcp_v2.native.runtime import compute_provenance


def reference(cfg, backend):
    n,L=cfg["n"],cfg["slices"]
    sopts={k:cfg[k] for k in ("step","warmup","target","bridge_weight","bridge_theta0",
                              "bridge_geometry","max_condition","collective_step","init_mode")}
    p=propagator.QuadratureStrang2(n,cfg["g"],cfg["dt"],backend="cpp" if backend=="cpp" else "numba")
    s=sampler.SlicePCNSampler(p,L,cfg["root_seed"],cfg["task_id"],[cfg["chain_id"]],
                              sampler_backend=backend,bridge_qr="shared",**sopts)
    pairs=[tuple(x) for x in cfg["pairs"]]
    times=sorted({x for pair in pairs for x in pair})
    names=[name for name,_ in widths(n)]
    out=defaultdict(list)
    if cfg["trace"]==2:
        out["initial_fields"]=s.fields[0].copy()
        out["initial_layers"]=s.layers[:,0].copy()
    block=cfg["block_length"]
    every=cfg["measure_every"]
    for i in range(cfg["warmup"]+3*block*every):
        mask=s.sweep()[0]
        for k,val in dict(accepted=mask.astype("u1"),target=s.log_target[0],
                          slice_steps=s.steps[0],collective_step=s.collective_steps[0],
                          collective_accept=np.uint8(s.last_collective_accepted[0]),
                          reweight=s.reweight[0],rng_words=words(s.rng[0].bit_generator.state)).items():
            out[k].append(val)
        j=i+1-cfg["warmup"]
        if j<=0 or j%every:
            continue
        shared=stabilization.unequal_time_greens_qr_many(s.layers,s.trial,pairs,
            max_condition=cfg["max_condition"],max_residual=cfg["max_residual"],
            adaptive_dd_threshold=cfg["dd_threshold"],measurement_backend=backend,interval_qr="cached")
        singlet=correlators.measure_spin_singlets(s.layers,pairs,_shared_greens=shared,
            relatives=tuple(cfg["relatives"]),measurement_backend=backend)
        if cfg["trace"]==2:
            out["layers"].append(s.layers[:,0].copy())
            out["greens"].append(np.stack([[r[k][0] for k in ("density_t2","density_t1","G_t2_t1","H_t1_t2")]
                                             for r in shared["pairs"]]))
        if backend=="cpp":
            from reference.dqcp_v2.native.spin import multiplets
            rows,guard=multiplets(n,shared["pairs"])
            out["refined"].append(np.int32(guard["refined"]))
        else:
            rows=[correlators.spin_channels_multiplet(n,r["density_t2"],r["density_t1"],r["G_t2_t1"],
                                                      r["H_t1_t2"],measurement_backend="python")
                  for r in shared["pairs"]]
        up=shared["density"][L//2]
        equal=correlators.equal_time_spin_blocks(up,np.eye(2*n)-stabilization.dual_green(up),n,cfg["g"])
        endpoints=np.zeros((len(times),len(names)),complex)
        for pair,row in zip(pairs,rows):
            for t,key in zip(pair,("early_one_point","late_one_point")):
                endpoints[times.index(t)]=[row[key][name][0] for name in names]
        values=dict(singlet_one=singlet["one_point"][0],singlet_two=singlet["two_point"][0],
            spin=np.array([[r["two_point"][name][0] for name in names] for r in rows]),
            spin_one=endpoints,energy=complex(equal["energy"][0]),m2=complex(equal["m2"][0]),
            structure=np.array([complex(a[0]) for a in equal["S_L"]]))
        out["components"].append(np.stack([np.concatenate([r["components"][name][0] for name in names])
                                           for r in rows]))
        out["dd"].append(np.uint8(bool(shared["dd_promoted_chains"])))
        out["weight"].append(s.reweight[0])
        out["accept"].append(np.mean([a.mean() for a in out["accepted"][-every:]]))
        for key,array in values.items():
            out[key].append(np.asarray(array,dtype="<c16"))
    out["fields"]=s.fields[0].copy()
    result={k:np.asarray(v) for k,v in out.items()}
    for b in range(3):
        sl=slice(b*block,(b+1)*block)
        prefix=f"B{b+1}_"
        w=result["weight"][sl]
        result[prefix+"weight"]=np.array([sum(w)])
        result[prefix+"count"]=np.array([block],dtype="<i4")
        for k in values:
            result[prefix+k]=np.atleast_1d(sum(a*b for a,b in zip(w,result[k][sl])))
    return result


def make(config, destination, backend):
    cfg=validate(json.loads(config.read_text()))
    if cfg["warmup"]+3*cfg["block_length"]*cfg["measure_every"]>64:
        raise ValueError("the reference builder is for small fixtures, use existing archives for long runs")
    if cfg["n"]==8 and cfg["task_id"]=="stage1_N8_g1.0_main":
        from reference.dqcp_v2.cluster_stage1_campaign import STAGE1_SPECS,build_point_plans
        spec=STAGE1_SPECS["N8_g1.0"]
        plan=build_point_plans(spec)["main"]
        for k in ("pairs","relatives","dt","slices"):
            if plan[k]!=cfg[k]:
                raise ValueError(f"v2 plan mismatch {k}")
    path=destination/(config.stem+"-"+backend+".npz")
    if path.exists() or path.with_suffix(".json").exists():
        raise FileExistsError(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    start=time.perf_counter()
    values=reference(cfg,backend)
    if any(not np.isfinite(x).all() for x in values.values()):
        raise ArithmeticError("nonfinite oracle")
    np.savez_compressed(path,**values)
    source=Path(sampler.__file__).parent
    meta=dict(config=cfg,config_hash=identity(cfg),file=digest(path),backend=compute_provenance(backend,backend),
              reference_sources={str(p.relative_to(source)):digest(p) for p in sorted(source.rglob("*.py"))},
              origin="independent v2 replay",numpy=np.__version__,python=sys.version,
              job=os.getenv("SLURM_JOB_ID"),elapsed_s=time.perf_counter()-start)
    if backend=="cpp":
        meta["layer_sha256"]=digest(os.environ["DQCP_V2_LAYER_LIB"])
    write_json(path.with_suffix(".json"),meta)
    print(path,meta["file"],len(values),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("dest",type=Path)
    parser.add_argument("configs",nargs="+",type=Path)
    parser.add_argument("--backend",choices=("python","cpp"),default="cpp")
    args=parser.parse_args()
    for cfg in args.configs:
        make(cfg,args.dest,args.backend)
