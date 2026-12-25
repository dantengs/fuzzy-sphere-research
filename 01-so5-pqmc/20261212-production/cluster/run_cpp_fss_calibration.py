"""Deterministic blind equal-time FSS campaign; never submits jobs itself."""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0,str(ROOT))
from cluster import run_cpp_high_rank_spectrum as hr


def build_suite(suite="pilot",workers=1,chains=8,sweeps=None,warmup=None,batch_sweeps=50,
                include_n36=False,extra_g=(),c_theta=2.4,fss_lmax=None):
    suite=suite.removeprefix("fss_")
    for k,v,m in (("workers",workers,1),("chains",chains,2),("batch_sweeps",batch_sweeps,1)):
        if type(v) is not int or v<m: raise ValueError(k+" out of range")
    if suite not in ("smoke","ed_verify","pilot","production"): raise ValueError("unknown suite")
    if not math.isfinite(c_theta) or c_theta<=0:raise ValueError("c_theta must be finite and positive")
    if fss_lmax is not None and (type(fss_lmax) is not int or fss_lmax<1):
        raise ValueError("fss_lmax must be an integer >=1 or None")
    ns={"smoke":[4,5],"ed_verify":[3,4,5],"pilot":[12,16,20,24,32],"production":[12,16,20,24,32,48]}[suite]
    if include_n36:
        if suite!="production": raise ValueError("N36 only belongs to production")
        ns=sorted(ns+[36])
    gs=[1.] if suite in ("smoke","ed_verify") else [.45,.60,.72,.82,.90,.96,1.04,1.15,1.30,1.45]
    gs=sorted({float(g) for g in gs+list(extra_g)})
    if any(not math.isfinite(g) or not 0<g<=4 for g in gs): raise ValueError("couplings must be finite in (0,4]")
    sweeps=(4 if suite=="smoke" else 800) if sweeps is None else sweeps
    warmup=(2 if suite=="smoke" else 250) if warmup is None else warmup
    if type(sweeps) is not int or sweeps<1 or type(warmup) is not int or warmup<0: raise ValueError("invalid sweeps/warmup")
    tasks=[]
    for n in ns:
        for g in gs:
            for propagator in (["joint","strang4"] if suite=="ed_verify" else ["strang4"]):
                for dt in ([.025,.05] if suite=="ed_verify" else [.04]):
                    slices=max(2,2*round((.32 if suite=="smoke" else c_theta*math.sqrt(n))/(2*dt)))
                    label=f"N{n:02d}_g{g:.8g}_{propagator}_dt{dt:.4g}"
                    if float(f"{g:.8g}")!=g:
                        label+="_ghex"+hashlib.sha256(g.hex().encode()).hexdigest()[:12]
                    identity=f"fss_v1:{n}:{g.hex()}:{propagator}:{dt.hex()}"
                    seed=100000+int(hashlib.sha256(identity.encode()).hexdigest()[:8],16)
                    tasks.append(dict(task_id=label,suite=suite,n=n,g=g,theta=slices*dt,slices=slices,dt=dt,
                        workers=workers,chains=chains,sweeps=sweeps,warmup=warmup,batch_sweeps=batch_sweeps,
                        seed=seed,method="pcn",backend="banded",engine="cpp",step=min(.95,max(.15,1.35*n**(-.38)*(.05/dt)**.25)),
                        propagator=propagator,fss_lmax=n-1 if fss_lmax is None else min(fss_lmax,n-1),bridge_weight=.25,bridge_theta0=.9,
                        auto_tune_step=True,measure_every=1,angular=False,multipoles=False,correlator_tau_steps=None))
    if len({t["task_id"] for t in tasks})!=len(tasks):raise ValueError("task ID collision")
    return tasks


def compare_finite_theta_ed(results):
    """Explicit validation only: construct exactly the same finite-theta trial state.

    Caller freezes all sampled task identities on disk before this function is
    invoked. Neither this function nor its imports run during blind planning.
    """
    import numpy as np
    from scipy.sparse import eye
    from scipy.sparse.linalg import expm_multiply
    from so5_sphere_qmc.ed import hamiltonian
    from so5_sphere_qmc.angular import fss_observables_ed
    refs={};rows=[]
    def comparison(value,error,reference):
        if value is None:return {"status":"missing_qmc_measurement","ed":reference}
        bias=float(value-reference)
        return {"mean":float(value),"se":float(error) if error is not None else None,"ed":float(reference),"bias":bias,
                "z":bias/error if error is not None and error>0 else None}
    for result in results:
        cfg=result["provenance"]["task"]
        n,g,theta,lmax=cfg["n"],cfg["g"],cfg["theta"],cfg["fss_lmax"]
        if n not in (3,4,5):raise ValueError("ED validation is explicitly limited to N=3,4,5")
        key=(n,g,theta,lmax)
        if key not in refs:
            states,h=hamiltonian(n,g);trial=np.zeros(len(states))
            trial[states.index(sum(9 << (4*m) for m in range(n)))]=1.
            shift=float(np.min(h.diagonal()))
            psi=expm_multiply(-theta/2*(h-shift*eye(h.shape[0],format="csr")),trial)
            norm=np.linalg.norm(psi)
            if not np.isfinite(norm) or norm<=0:raise FloatingPointError("ED finite-projection state normalization failed")
            psi/=norm
            refs[key]={"energy":float(psi@(h@psi)),**fss_observables_ed(states,psi,n,lmax)}
        ref=refs[key];fss=result.get("fss",{});comp={}
        comp["energy"]=comparison(result.get("energy"),result.get("energy_se"),ref["energy"])
        for field in ("m2","m5_pow4"):
            comp[field]=comparison(fss.get(field,result.get(field)),fss.get(field+"_se",result.get(field+"_se")),ref[field])
        for field in ("s_para","s_perp","s_curr"):
            comp[field]=[comparison(v,e,r) for v,e,r in zip(fss.get(field,[None]*(lmax+1)),fss.get(field+"_se",[None]*(lmax+1)),ref[field])]
        rows.append({"task_id":cfg["task_id"],"n":n,"g":g,"theta":theta,"dt":cfg["dt"],"propagator":cfg["propagator"],"comparisons":comp})
    return {"schema":1,"explicit_validation":True,"tuning_modified":False,"rows":rows,
            "reference":"normalized exp(-Theta H/2)|trial>; same g,N and actual rounded Theta as each QMC row",
            "interpretation":"biases include statistical and time-step errors; finite-theta ED comparison is not a ground-state projection certificate"}


def compare_ed(frozen,paths):
    """Open references only after a serialized blind result has been frozen."""
    if not frozen.get("tuning_frozen") or frozen.get("ed_used") is not False:
        raise ValueError("ED comparison requires explicitly frozen blind tuning")
    references=[]
    for path in paths:
        data=json.loads(Path(path).read_text(encoding="utf-8"))
        reference=data.get("summary",data) if isinstance(data,dict) else {}
        differences={k:frozen["summary"][k]-reference[k] for k in ("gc","invnu","DeltaPhi","DeltaS")
                     if isinstance(frozen["summary"].get(k),(float,int)) and isinstance(reference.get(k),(float,int))}
        references.append({"path":str(path),"sha256":hr.file_digest(path),"data":data,
                           "blind_minus_reference":differences,"comparison_status":"shared_summary_fields" if differences else "no_matching_summary_fields"})
    return {"tuning_frozen":True,"blind_summary":frozen["summary"],"references":references,
            "policy":"post-freeze comparison only; no fitting parameter was changed"}


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--suite",choices=[s for root in ("smoke","ed_verify","pilot","production") for s in (root,"fss_"+root)],default="pilot")
    p.add_argument("--out-dir",type=Path,required=True)
    for name,default in (("workers",1),("chains",8),("sweeps",None),("warmup",None),("batch-sweeps",50),("shard-count",1),("shard-index",None),("bootstrap",200)):
        p.add_argument("--"+name,type=int,default=default)
    for name in ("include-n36","merge-shards","analyze","list-tasks","ed-verify-comparison"):
        p.add_argument("--"+name,action="store_true")
    p.add_argument("--extra-g",type=float,action="append",default=[])
    p.add_argument("--only-task",action="append",default=[])
    p.add_argument("--write-plan",type=Path)
    p.add_argument("--ed-reference",type=Path,action="append",default=[])
    p.add_argument("--frozen-tuning",type=Path,help="explicit frozen blind report required for ED reference reads")
    p.add_argument("--anisotropy-threshold",type=float,default=.01)
    p.add_argument("--max-anisotropy-snr",type=float)
    p.add_argument("--c-theta",type=float,default=2.4)
    p.add_argument("--bracket-grid-floor",type=float)
    p.add_argument("--fss-lmax",type=int,help="maximum harmonic rank (default: full N-1 spectrum)")
    p.add_argument("--collapse-n-min",type=int,help="minimum N for primary collapses/crossings; RG and sensitivity windows retain all sizes")
    a=p.parse_args(argv)
    try:
        tasks=build_suite(a.suite,a.workers,a.chains,a.sweeps,a.warmup,a.batch_sweeps,a.include_n36,a.extra_g,a.c_theta,a.fss_lmax)
        if a.collapse_n_min is not None and a.collapse_n_min<2:raise ValueError("collapse_n_min must be >=2")
        if set(a.only_task)-{t["task_id"] for t in tasks} or len(a.only_task)!=len(set(a.only_task)): raise ValueError("unknown or duplicate task")
        tasks=[t for t in tasks if not a.only_task or t["task_id"] in a.only_task]
        if a.shard_count<1 or a.chains//a.shard_count<2: raise ValueError("need >=2 chains per shard")
        if a.shard_index is not None and not 0<=a.shard_index<a.shard_count: raise ValueError("invalid shard index")
        if a.shard_index is not None and (a.merge_shards or a.analyze or a.ed_verify_comparison): raise ValueError("cannot analyze or merge a single shard")
        if a.shard_count>1 and a.shard_index is None and not (a.merge_shards or a.analyze or a.ed_verify_comparison or a.write_plan or a.list_tasks or a.ed_reference): raise ValueError("specify --shard-index or --merge-shards")
        if a.ed_reference and not a.frozen_tuning: raise ValueError("--ed-reference requires --frozen-tuning (explicit freeze)")
        if a.ed_verify_comparison and a.suite.removeprefix("fss_")!="ed_verify":raise ValueError("--ed-verify-comparison requires ed_verify suite")
        if a.bootstrap<2 or not math.isfinite(a.anisotropy_threshold) or a.anisotropy_threshold<=0: raise ValueError("invalid analysis options")
        for val in (a.max_anisotropy_snr,a.bracket_grid_floor):
            if val is not None and (not math.isfinite(val) or val<=0):raise ValueError("SNR and bracket floor must be finite positive values")
    except ValueError as exc: p.error(str(exc))
    payload=[]
    if a.write_plan:
        common=["--suite",a.suite,"--workers",str(a.workers),"--chains",str(a.chains),"--batch-sweeps",str(a.batch_sweeps),"--shard-count",str(a.shard_count),"--out-dir",str(a.out_dir),"--c-theta",repr(a.c_theta)]
        for flag,val in (("--sweeps",a.sweeps),("--warmup",a.warmup),("--fss-lmax",a.fss_lmax)):
            if val is not None:common += [flag,str(val)]
        if a.include_n36:common += ["--include-n36"]
        for g in a.extra_g:common += ["--extra-g",repr(g)]
        hr.atomic_json(a.write_plan,{"schema":1,"ed_policy":"no reference opened; require explicit frozen-tuning for comparison",
            "sampled_table":[{"task":t,"fingerprint":hr.fingerprint(t,payload),"sampling":[hr.sampling_plan(t,"shard",a.shard_count,i) for i in range(a.shard_count)]} for t in tasks],
            "production_commands":[["sbatch","cluster/epyc9755_fss_g_cal.sbatch",*common,"--only-task",t["task_id"],"--shard-index",str(i)] for t in tasks for i in range(a.shard_count)],
            "merge_command":["python","cluster/run_cpp_fss_calibration.py",*common,"--merge-shards"],
            "analysis_command":["python","cluster/run_cpp_fss_calibration.py",*common,"--analyze",
                *(["--collapse-n-min",str(a.collapse_n_min)] if a.collapse_n_min is not None else [])]})
    if a.list_tasks:
        for t in tasks:print(t["task_id"])
    if a.list_tasks or a.write_plan:return 0
    if a.ed_reference:
        frozen=json.loads(a.frozen_tuning.read_text(encoding="utf-8"))
        hr.atomic_json(a.out_dir/"fss_ed_comparison.json",compare_ed(frozen,a.ed_reference))
        return 0
    results=[];failures=[]
    for t in tasks:
        try:
            if a.merge_shards:r=hr.merge_task(t,None,payload,a.out_dir,a.shard_count)
            elif a.analyze or a.ed_verify_comparison:
                r=hr.load_validated(a.out_dir/(t["task_id"]+".json"),hr.fingerprint(t,payload))
                if r["provenance"]["sampling"]["mode"]=="shard" or r["provenance"]["sampling"]["shard_count"]!=a.shard_count: raise ValueError("analysis requires complete requested sampling")
            else:r=hr.run_task(t,None,payload,a.out_dir,a.shard_index,a.shard_count)
            results.append(r)
        except Exception as exc:failures.append({"task_id":t["task_id"],"error":str(exc),"status":hr.failure_kind(exc)})
    if a.analyze and not failures:
        from cluster.fss_g_cal_analysis import analyze_calibration
        # Never pool distinct time steps/integrators into one (N,g) datum.
        groups={}
        for r in results:
            t=r["provenance"]["task"];groups.setdefault((t["propagator"],t["dt"]),[]).append(r)
        for (prop,dt),rows in groups.items():
            report=analyze_calibration(rows,bootstrap=a.bootstrap,anisotropy_threshold=a.anisotropy_threshold,max_anisotropy_snr=a.max_anisotropy_snr,bracket_grid_floor=a.bracket_grid_floor,collapse_n_min=a.collapse_n_min)
            hr.atomic_json(a.out_dir/f"fss_frozen_{prop}_dt{dt:.4g}.json",report)
    if a.ed_verify_comparison and not failures:
        hr.atomic_json(a.out_dir/"fss_ed_validation_freeze.json",{"sampling_frozen":True,"ed_opened":False,
            "tasks":[{"task":r["provenance"]["task"],"fingerprint":r["provenance"]["fingerprint"],"sampling_fingerprint":r["provenance"]["sampling_fingerprint"]} for r in results]})
        hr.atomic_json(a.out_dir/"fss_finite_theta_ed_comparison.json",compare_finite_theta_ed(results))
    tag=("_"+tasks[0]["task_id"] if len(tasks)==1 else "")+(f"_s{a.shard_index}of{a.shard_count}" if a.shard_index is not None else "")
    hr.atomic_json(a.out_dir/("fss_manifest"+tag+".json"),{"suite":a.suite,"completed":[r["task_id"] for r in results],"failures":failures,"invocation":sys.argv[1:] if argv is None else argv})
    return int(bool(failures))


if __name__=="__main__":raise SystemExit(main())
