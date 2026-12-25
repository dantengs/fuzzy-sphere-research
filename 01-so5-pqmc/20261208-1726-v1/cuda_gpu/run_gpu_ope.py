"""Native CUDA finite-projection three-point OPE campaigns and correlated shard analysis."""
import argparse
import json
import math
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import run_cpp_high_rank_spectrum as hr
from cpp_cpu.ope import (CompiledTriplePlan, build_time_triples, required_two_point_operators,
                         standard_ope_specs, summarize_ope_correlators, triple_spec)
from cpp_cpu.wrapper import CompiledPlan
from cuda_gpu import run_cuda_gpu
from cuda_gpu.calibration_shards import archive_path, publish_result, shard_path
from cuda_gpu.run_gpu_g_calibration import _devices


# N=4 is absent from the portable N5..12 table. Pin its selected_g receipt from
# that table's upstream audit (relative to the JSON's "source" directory).
N4_SOURCE = ("N04/raw/cluster_only__Tcc_v0.0.1_20261011_results_j5_v0115_20261012/"
             "0ee7a47f__selected_g.toml")
N4_SHA = "0ee7a47f4cbd4139310e176d5e1c2e6a9f6cbee15a08314e4372ba233681460f"


def plans(n):
    triple = CompiledTriplePlan(n, standard_ope_specs(n))
    pair = CompiledPlan(n, required_two_point_operators(triple.specs, n))
    return triple, pair


def build_suite(suite="ed_ope", *, chains=8, warmup=250, sweeps=800, measure_every=1,
                dtau_l=(1,2), dtau_r=(1,2), n_anchors=2, min_buffer=2,
                devices=(0,), chunk_chains=None):
    by_suite = {"ed_ope": (4,5,8), "large_n_ope": (12,16,20,24)}
    if suite not in by_suite:
        raise ValueError("unknown OPE suite " + str(suite))
    for name, value, lower in (("chains",chains,2), ("warmup",warmup,0), ("sweeps",sweeps,1),
                               ("measure_every",measure_every,1), ("n_anchors",n_anchors,1),
                               ("min_buffer",min_buffer,0)):
        if type(value) is not int or value < lower:
            raise ValueError(f"{name} must be an integer >= {lower}")
    if not devices or any(type(x) is not int or x < 0 for x in devices):
        raise ValueError("invalid CUDA device ordinals")
    if chunk_chains is not None and (type(chunk_chains) is not int or chunk_chains < 1):
        raise ValueError("invalid CUDA chain chunk size")
    if not dtau_l or not dtau_r:
        raise ValueError("both triple lag lists must be nonempty")
    reference = ROOT/"results/tcc_reference/tcc_unified_N5_12.json"
    sizes = json.loads(reference.read_text(encoding="utf-8"))["sizes"] if suite=="ed_ope" else {}
    rows = []
    for n in by_suite[suite]:
        if n==4:
            g, source = .8870575105187036, {"receipt": N4_SOURCE, "sha256": N4_SHA, "tcc_version": "0.1.15"}
        elif str(n) in sizes:
            g = float(sizes[str(n)]["g_star"])
            source = {"receipt": str(reference.relative_to(ROOT).as_posix()),
                      "sha256": hr.file_digest(reference), "field": f"sizes.{n}.g_star"}
        else:
            g, source = 1., {"policy": "fixed large-N scan coupling"}
        dt = .04
        slices = 2*math.ceil(2.30*math.sqrt(n)/(2*dt))
        triples,pairs = build_time_triples(slices,dtau_l,dtau_r,n_anchors=n_anchors,min_buffer=min_buffer)
        triple,pair = plans(n)
        rows.append(dict(task_id=f"N{n:02d}_ope",suite=suite,n=n,g=g,coupling_source=source,
            slices=slices,theta=slices*dt,dt=dt,chains=chains,warmup=warmup,sweeps=sweeps,
            measure_every=measure_every,n_anchors=n_anchors,min_buffer=min_buffer,
            dtau_l=sorted(set(dtau_l)),dtau_r=sorted(set(dtau_r)),triples=[list(t) for t in triples],
            pairs=[list(p) for p in pairs],devices=list(devices),chunk_chains=chunk_chains,
            seed=2026120400+10007*n,step=min(.95, max(.15, 1.35*n**(-.38)*(.05/dt)**.25)),
            method="pcn",bridge_weight=.25,bridge_theta0=.9,
            operator_plan_fingerprint=pair.fingerprint,triple_plan_fingerprint=triple.fingerprint))
    return rows


def _provenance(cfg, payload, sampling):
    return dict(schema=1,engine="cuda_gpu", task=cfg,operators=payload,
                fingerprint=hr.fingerprint(cfg,payload), sampling=sampling,
                sampling_fingerprint=hr.sampling_fingerprint(cfg,payload,sampling),
                operator_plan_fingerprint=cfg["operator_plan_fingerprint"],
                triple_plan_fingerprint=cfg["triple_plan_fingerprint"])


def _header(cfg, sid, count):
    return dict(version=1, sampling_fingerprint=sid, operator_plan_fingerprint=cfg["operator_plan_fingerprint"],
                triple_plan_fingerprint=cfg["triple_plan_fingerprint"], triples=cfg["triples"],
                pairs=cfg["pairs"], count=count)


def _arrays(raw, cfg, triple, pair, chains):
    weight, exponent = raw["chain_weights_xf"]
    arr = dict(weight_mantissa=np.asarray(weight),weight_exponent=np.asarray(exponent),
               pair_sums=np.asarray(raw["pair_sums"]),triple_sums=np.asarray(raw["triple_sums"]))
    for name, v in arr.items():
        if name in ("triple_sums","pair_sums"):
            items,width = (cfg["triples"],triple.width) if name=="triple_sums" else (cfg["pairs"],pair.width)
            shape=(chains,len(items),3,width)
        else:
            shape=(chains,)
        if v.shape!=shape or v.dtype!=(np.int64 if name=="weight_exponent" else np.float64):
            raise ValueError("invalid OPE archive shape or dtype for " + name)
        if not np.isfinite(v).all():
            raise ValueError("nonfinite OPE archive " + name)
    if not np.all(((weight==0) & (exponent==0)) | ((weight>=.5) & (weight<1.))):
        raise ValueError("invalid canonical chain weights in OPE archive")
    if any(np.any(arr[k][weight==0]) for k in ("triple_sums","pair_sums")):
        raise ValueError("nonzero OPE sum for zero-weight chain")
    return arr


def _write_archive(path, header, arrays):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:
            temporary=Path(f.name)
            np.savez_compressed(f, header=np.array(json.dumps(header,sort_keys=True)), **arrays)
            f.flush()
            os.fsync(f.fileno())
        try:
            os.link(temporary,path)
        except FileExistsError:
            if hr.file_digest(temporary)!=hr.file_digest(path):
                raise ValueError("existing OPE raw archive has different measurements")
    finally:
        if temporary:
            temporary.unlink(missing_ok=True)
    return hr.file_digest(path)


def _load_archive(path, cfg, prov, triple, pair):
    sid=prov["sampling_fingerprint"]
    raw_path=archive_path(path,sid)
    if hr.file_digest(raw_path)!=prov["raw_sha256"]:
        raise ValueError("raw OPE archive digest mismatch")
    count=1+(cfg["sweeps"]-1)//cfg["measure_every"]
    with np.load(raw_path,allow_pickle=False) as z:
        if json.loads(z["header"].item()) != _header(cfg,sid,count):
            raise ValueError("OPE archive metadata mismatch")
        return _arrays(dict(chain_weights_xf=(z["weight_mantissa"],z["weight_exponent"]),
            triple_sums=z["triple_sums"],pair_sums=z["pair_sums"]),cfg,triple,pair,sum(prov["sampling"]["chains"]))


def _report(arrays,cfg,triple,pair):
    from cuda_gpu.ope_output import build_ope_data
    count=1+(cfg["sweeps"]-1)//cfg["measure_every"]
    data=build_ope_data(triple,pair,cfg["triples"],cfg["pairs"],arrays["triple_sums"],
        arrays["pair_sums"],(arrays["weight_mantissa"],arrays["weight_exponent"]),count,cfg["slices"],cfg["dt"])
    return summarize_ope_correlators(data)


def _json_finite(value):
    # The shared analysis uses NaN for unavailable ratios/LOO errors. JSON null
    # preserves that meaning alongside its explicit normalization diagnostic.
    if isinstance(value, dict):
        return {k:_json_finite(v) for k,v in value.items()}
    if isinstance(value, (tuple,list)):
        return [_json_finite(v) for v in value]
    if isinstance(value,np.ndarray):
        return _json_finite(value.tolist())
    if isinstance(value,np.generic):
        return _json_finite(value.item())
    return None if isinstance(value,float) and not math.isfinite(value) else value


def run_task(cfg,out,*,shard_count=1,shard_index=None,merge=False,analyze=False,runner=None):
    triple,pair=plans(cfg["n"])
    if (triple.fingerprint!=cfg["triple_plan_fingerprint"] or pair.fingerprint!=cfg["operator_plan_fingerprint"]):
        raise ValueError("recompiled OPE or pair plan fingerprint differs from campaign")
    payload=[triple_spec(op) for op in triple.specs]
    mode="shard" if shard_index is not None else "merged" if merge or shard_count>1 else "unsharded"
    sampling=hr.sampling_plan(cfg,mode,shard_count,shard_index)
    prov=_provenance(cfg,payload,sampling)
    path=(shard_path(cfg,out,shard_index,shard_count) if mode=="shard"
          else Path(out)/(cfg["task_id"]+".json"))
    if path.exists():
        stored=hr.load_validated(path,prov["fingerprint"],sampling)
        arrays=_load_archive(path,cfg,stored["provenance"],triple,pair)
        if analyze:
            return _json_finite(_report(arrays,cfg,triple,pair))
        return stored
    if mode=="merged":
        if not merge:
            raise ValueError("missing merged OPE result; use --merge-shards")
        chunks,sources=[],[]
        for index in range(shard_count):
            src=shard_path(cfg,out,index,shard_count)
            sampled=hr.sampling_plan(cfg,"shard",shard_count,index)
            p=hr.load_validated(src,prov["fingerprint"],sampled)["provenance"]
            chunks.append(_load_archive(src,cfg,p,triple,pair))
            sources.append(dict(path=str(archive_path(src,p["sampling_fingerprint"])),sha256=p["raw_sha256"],
                index=index,seed=sampled["seeds"][0],chains=sampled["chains"][0],
                sampling_fingerprint=p["sampling_fingerprint"]))
        arrays={k:np.concatenate([chunk[k] for chunk in chunks],axis=0) for k in chunks[0]}
        prov.update(raw_shards=sources,raw_shards_fingerprint=hr.fingerprint(sources,[]))
    else:
        if analyze:
            raise ValueError("missing complete OPE run for analysis")
        runner=run_cuda_gpu if runner is None else runner
        opts={k:cfg[k] for k in ("n","g","theta","slices","warmup","sweeps","step","method",
            "bridge_weight","bridge_theta0","measure_every","devices","chunk_chains")}
        _,raw=runner(**opts,chains=sampling["chains"][0],seed=sampling["seeds"][0],
            operators=pair.operators,ope_operators=triple.specs,ope_triples=cfg["triples"],
            store_raw_ope=False,_return_raw=True)
        data=raw["ope_data"]
        if (raw["correlator_data"]["operator_plan_fingerprint"]!=pair.fingerprint or
                data["triple_plan_fingerprint"]!=triple.fingerprint or
                list(map(list,raw["triples"]))!=cfg["triples"] or list(map(list,raw["pairs"]))!=cfg["pairs"] or
                data["count"]!=1+(cfg["sweeps"]-1)//cfg["measure_every"]):
            raise ValueError("native OPE geometry or fingerprint mismatch")
        arrays=_arrays(dict(raw,chain_weights_xf=data["chain_weights_xf"]),cfg,triple,pair,sampling["chains"][0])
    sid=prov["sampling_fingerprint"]
    prov["raw_sha256"]=_write_archive(archive_path(path,sid),_header(cfg,sid,
                    1+(cfg["sweeps"]-1)//cfg["measure_every"]), arrays)
    report=_json_finite(_report(arrays,cfg,triple,pair))
    result=publish_result(path,dict(task_id=cfg["task_id"],status="completed",provenance=prov,
        n=cfg["n"],g=cfg["g"],theta=cfg["theta"],dt=cfg["dt"],chains=sum(sampling["chains"]),
        operator_plan_fingerprint=pair.fingerprint,triple_plan_fingerprint=triple.fingerprint,ope=report))
    return result["ope"] if analyze else result


def _lags(values):
    try:
        lags=[int(i) for text in values for i in text.split(",")]
    except ValueError as exc:
        raise ValueError("lags must be integer slice separations") from exc
    if not lags or min(lags)<0:
        raise ValueError("lags must be nonnegative")
    return lags


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite",choices=("ed_ope","large_n_ope"),default="ed_ope")
    parser.add_argument("--out-dir",type=Path)
    parser.add_argument("--devices",type=_devices,default=[0])
    parser.add_argument("--dtau-l",nargs="+",default=["1,2"],metavar="STEPS")
    parser.add_argument("--dtau-r",nargs="+",default=["1,2"],metavar="STEPS")
    for name,default in (("chains",8),("chunk-chains",None),("warmup",250),("sweeps",800),
            ("measure-every",1),("n-anchors",2),("min-buffer",2),("shard-count",1),("shard-index",None)):
        parser.add_argument("--"+name,type=int,default=default)
    parser.add_argument("--write-plan",type=Path)
    parser.add_argument("--list-tasks",action="store_true")
    parser.add_argument("--merge-shards",action="store_true")
    parser.add_argument("--analyze",action="store_true")
    parser.add_argument("--only-task",action="append")
    args=parser.parse_args(argv)
    try:
        if args.out_dir is None and not(args.write_plan or args.list_tasks):
            raise ValueError("--out-dir is required for production or analysis")
        tasks=build_suite(args.suite,chains=args.chains,warmup=args.warmup,sweeps=args.sweeps,
            measure_every=args.measure_every,dtau_l=_lags(args.dtau_l),dtau_r=_lags(args.dtau_r),
            n_anchors=args.n_anchors,min_buffer=args.min_buffer,devices=args.devices,chunk_chains=args.chunk_chains)
        ids={t["task_id"] for t in tasks}
        if args.only_task and (set(args.only_task)-ids or len(args.only_task)!=len(set(args.only_task))):
            raise ValueError("unknown or duplicate task ID")
        tasks=[t for t in tasks if not args.only_task or t["task_id"] in args.only_task]
        if args.shard_count<1 or args.chains//args.shard_count<max(2,len(args.devices)):
            raise ValueError("insufficient chains per shard or CUDA worker")
        if args.shard_index is not None and (not 0<=args.shard_index<args.shard_count or args.analyze or args.merge_shards):
            raise ValueError("invalid shard selection")
        if args.shard_count>1 and args.shard_index is None and not any((
                args.merge_shards,args.analyze,args.write_plan,args.list_tasks)):
            raise ValueError("sharded production requires --shard-index")
    except ValueError as exc:
        parser.error(str(exc))
    if args.write_plan:
        rows=[]
        for cfg in tasks:
            specs=[triple_spec(op) for op in standard_ope_specs(cfg["n"])]
            shards=(args.shard_count>1 or args.shard_index is not None)
            sampling=[hr.sampling_plan(cfg,"shard",args.shard_count,i) for i in range(args.shard_count)] if shards else [
                hr.sampling_plan(cfg)]
            rows.append(dict(task=cfg,operators=specs,fingerprint=hr.fingerprint(cfg,specs),sampling=sampling))
        hr.atomic_json(args.write_plan,dict(schema=1,suite=args.suite,sampled_table=rows))
    if args.list_tasks:
        print("\n".join(t["task_id"] for t in tasks))
    if args.write_plan or args.list_tasks:
        return 0
    reports,failures={},[]
    for cfg in tasks:
        try:
            reports[cfg["task_id"]]=run_task(cfg,args.out_dir,shard_count=args.shard_count,
                shard_index=args.shard_index,merge=args.merge_shards,analyze=args.analyze)
        except Exception as exc:
            failures.append(dict(task_id=cfg["task_id"],error=str(exc),status=hr.failure_kind(exc)))
    tag="_"+tasks[0]["task_id"] if len(tasks)==1 else ""
    if args.shard_index is not None:
        tag+=f"_s{args.shard_index}of{args.shard_count}"
    hr.atomic_json(args.out_dir/("manifest"+tag+".json"),dict(suite=args.suite,completed=list(reports),failures=failures))
    if args.analyze and not failures:
        hr.atomic_json(args.out_dir/("ope_analysis"+tag+".json"),reports)
    return int(bool(failures))


if __name__=="__main__":
    raise SystemExit(main())
