"""Offline replay for T transfer receipts. No solver, archived program or ED import."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import re

from design import G,HERE,LIMIT,MATCH,METHODS,NODE,TOL,digest,frozen,need,pair_test,read,transfer
from cluster import MEM_GIB,archive,files,files_of,hashdata
from audit import listed


BASE = HERE.parents[1]/"results_cluster"
PROOFS = BASE/"spin5_t_warm"
HIST = BASE/"spin5_t"
JOIN = "8a18ba557227c33f2a013e1c26f148e9d7d8c272d4492dfe5f8d8f2f3c453fb8"
REFS = {6:"calibration_n6/raw/hi/pilot/stress.json",10:"calibration_n10/dmrg/hi/stress.json"}


def verify_sources(data,revision,repo):
    staged = listed(data["staged.sha256"])
    source = listed(data["snapshot/source.sha256"])
    native = listed(data["snapshot/native.sha256"])
    need(len(staged)==revision["files"]+1 and
         staged["revision.json"]==hashdata(data["revision.json"]),"incomplete deployment")
    need(source=={dest:h for h,dest,src in files()} and
         all(staged[src]==h for h,_,src in files()),"wrong frozen snapshot")
    need(digest(HERE.parents[2]/"qa/n6/cache.sha256")==hashdata(data["qa/n6/cache.sha256"])==
         staged["qa/n6/cache.sha256"],"cache changed")
    need(native=={**listed(data["qa/n6/cache.sha256"]),
                   "v0.4.0/tools/verify_native/join.so":JOIN},"native mismatch")
    need(listed(data["inputs.sha256"])=={**staged,**{"snapshot/"+k:h for k,h in
         {**source,**native}.items()}},"inputs mismatch")
    if repo:
        blob,contents = archive(revision["sha"])
        need(revision["archive_sha256"]==hashdata(blob) and
             all(staged[k]==hashdata(v) for k,v in contents.items()),"different measured archive")
    return source


def allocation(data,job,n):
    meta = dict(x.split("=",1) for x in data[f"logs/{job}.final"].decode().split() if "=" in x)
    lines = data[f"logs/twarm-{job}.out"].decode().splitlines()
    need(meta["JobId"]==job and meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0"
         and meta["NodeList"]==NODE and meta["CPUs/Task"]=="16" and
         meta["MinMemoryNode"]==f"{MEM_GIB[n]}G" and meta["ReqB:S:C:T"]=="0:0:*:1"
         and lines[-1]=="FINISHED "+job,"wrong Slurm status")
    pins = [json.loads(s.split(" ",1)[1]) for s in lines if s.startswith("PHYSICAL_CORES ")]
    need(len(pins)==4 and all(p==pins[0] for p in pins),"inconsistent affinity")
    p = pins[0]
    need(p["host"].split(".")[0]==NODE and p["task"]==len(set(p["cpus"]))==
         len(set(p["siblings"]))==16 and set(p["cpus"])<=set(p["allowed"]),"wrong cores")
    for cpu,siblings in zip(p["cpus"],p["siblings"]):
        need(set(map(int,siblings.split(","))).intersection(p["cpus"])=={cpu},"SMT collision")
    hours,minutes,seconds = map(int,meta["RunTime"].split(":"))
    return dict(node=NODE,cpus=p["cpus"],slurm_s=3600*hours+60*minutes+seconds,
                requested_cores=16,logical_allocated=int(meta["NumCPUs"]),mem_gib=MEM_GIB[n])


def resource(t,job,n,phase):
    need(t["job"]==job and t["stage"]==phase and t["cores"]==16 and t["node"]==NODE and
         t["returncode"]==0 and t["elapsed"]>0 and 0<t["peak_kib"]<MEM_GIB[n]*2**20,phase)
    return dict(wall_s=t["elapsed"],cpu_s=t["cpu_s"],peak_gib=t["peak_kib"]/2**20,
                reserved_core_h=16*t["elapsed"]/3600)


def numerical_reference(n):
    if n not in REFS:
        return None
    path = BASE/REFS[n]
    r = read(path)
    need(r["N"]==n and r["g"]==G[n] and r["passed"] and r["role"]=="stress","bad reference")
    return dict(E=r["energy"][0],slope=r["slope"][0],g=r["g"],job=r["job"],M=r["M"],
                sha256=digest(path),source=REFS[n])


def track(data,revision,job,n,method,seal,source):
    base = "warm/"+method+"/"
    def readout(k):
        return json.loads(data[base+k+".json"])
    meta = readout("result")
    rows = meta["rows"]
    ident = meta["identity"]
    prior = read(HIST/seal["path"]/"result.json")
    old = prior["rows"][-1]
    cap = old["M"]
    spin = method=="spin"
    need(ident["revision"]==revision["sha"] and ident["job"]==job and ident["N"]==n
         and ident["problem"]=="T-warm-v1" and ident["sector"]==[0,0,4] and ident["nroots"]==1
         and ident["threads"]==16 and ident["source"]==hashdata(data["inputs.sha256"])
         and ident["parent"]==seal and ident["g"]==G[n] and ident["penalty_C2"]==(0. if spin else 8.)
         and ident["seed"]==prior["identity"]["seed"],"child identity")
    cfg = ident["settings"]
    need(cfg["algo"]==method and cfg["noise"]==0 and cfg["caps"]==[cap,cap] and
         cfg["extra"]==prior["identity"]["settings"]["extra"] and
         cfg["expanded_cuts"]==([n//2] if spin else []),"changed schedule")
    if spin:
        need(ident["single"]==[0,0,0,-4] and ident["space"]==16 and ident["tol"]==1e-7,
             "wrong Spin sector or iteration policy")
    else:
        need(ident["config"]==prior["identity"]["config"],"AB config")
    initial = readout("transfer")
    check_in = transfer(old,seal["g"],initial["measured"],G[n])
    need(initial==meta["transfer"] and all(initial[k]==v for k,v in check_in.items()),
         "wrong regression on fixed state")
    need(len(rows)==2,"number of rounds")
    for i,r in enumerate(rows):
        marker = base+f"checkpoints/generation_{i+1:08d}/"
        manifest = data[marker+"manifest.json"]
        checkpoint = json.loads(manifest)
        need(hashdata(manifest)==r["manifest"]==data[marker+"COMPLETE"].decode().strip() and
             checkpoint["identity"]==ident and checkpoint["generation"]==f"generation_{i+1:08d}",
             "wrong generation")
        need(r==readout(f"step-{i}") and r["M"]==cap and r["index"]==i
             and r["sweeps"]==2*(i+1) and abs(r["norm"]-1)<TOL and
             len(r["ritz"])==len(r["loss"])==2 and all(math.isfinite(r[k]) for k in LIMIT)
             and all(r[k]>0 for k in ("dmrg_s","measure_s","checkpoint_s")),"wrong round")
        if spin:
            sweeps = readout("sweeps")[2*i:2*i+2]
            need(checkpoint["history"]==readout("sweeps")[:2*i+2] and not checkpoint["rev"]
                 and [s["direction"] for s in sweeps]==["right","left"] and
                 abs(r["E"]-sweeps[-1]["aux"][0])<TOL and
                 all(s["cap"]==cap and len(s["records"])==n-1 and
                     sorted(v["k"] for v in s["records"])==list(range(1,n)) and
                     all(v["method"] in ("scalar","block2-olsen") and
                         max(v["residual"])<=ident["tol"] and
                         bool(v["expansion"])==(v["k"]==n//2) for v in s["records"])
                     for s in sweeps),"wrong Spin sweep")
        else:
            need(checkpoint["progress"]==dict(index=i,earlier=rows[:i]) and
                 checkpoint["state"]["dot"]==2 and r["seed"]==ident["seed"]+100*i+10 and
                 r["center"]==[checkpoint["state"]["center"]]*2,"wrong AB sweep")
    check = readout("check")
    obs = check["measured"]
    diff = {k:obs["H" if k=="E" else k]-rows[-1][k] for k in LIMIT}
    need(check["generation"]==2 and check["round"]==rows[-1] and check["target"]==
         [2*n,0,0,-4 if spin else 4] and check["reflected"]==spin and
         check["N"]==n and check["method"]==method and check["g"]==G[n] and
         check["manifest"]==rows[-1]["manifest"] and diff==check["difference"] and
         all(abs(v)<TOL for v in diff.values()) and obs["slope"]==-obs["P"] and
         all(abs(obs[k+"_norm"]-1)<TOL and math.isfinite(obs[k+"_residual"]) and
             obs[k+"_seconds"]>0 for k in ("H","L2","C2","P")),"wrong measurement")
    cost = {}
    for phase in ("solve","check"):
        imports = readout(phase+"-imports")
        need(set(imports.values())<=source.keys() and "fsdmrg.ed" in imports,"wrong snapshot")
        names = ({"spin_dmrg.jt_verify","tools.verify_join","spin_dmrg.charged_verify"}
                 if phase=="check" else
                 {"spin_dmrg.sweep","native_gemm","env_batch.benchmark"} if spin else
                 {"fsdmrg.ab","fsdmrg.paired"})
        need(names<=imports.keys(),"missing backend")
        name = phase+"-"+method
        t = json.loads(data[f"logs/{job}-{name}.json"])
        need(t["command"][-3:]==[str(n),method,phase],"command mismatch")
        cost[phase] = resource(t,job,n,name)
    total = {k:(max if k=="peak_gib" else sum)(v[k] for v in cost.values())
             for k in cost["solve"]}
    breakdown = dict(setup_s=meta["setup_s"],initial_measure_s=initial["measure_s"],
                     first_checkpoint_s=rows[0]["elapsed"],
                     first_dmrg_s=rows[0]["dmrg_s"],second_dmrg_s=rows[1]["dmrg_s"],
                     endpoint_load_s=check["load_s"],
                     **{k:sum(r[k] for r in rows) for k in ("dmrg_s","measure_s","checkpoint_s")})
    need(rows[0]["elapsed"]<rows[1]["elapsed"]<cost["solve"]["wall_s"] and
         check["elapsed"]<cost["check"]["wall_s"],"impossible worker times")
    result = dict(method=method,cap=cap,parent=seal,initial=initial,rounds=rows,
                  drift={k:rows[1][k]-rows[0][k] for k in LIMIT},measured=obs,
                  difference=diff,breakdown=breakdown,total=total,**cost)
    return meta,result


def sweep_timers(data,job,n,cap):
    """Adapt calibration/scans.py and spin5_t/report.py to four warm sweeps."""
    log = data[f"logs/twarm-{job}.out"].decode()
    dims = [int(x) for x in re.findall(r"Bond dimension\s*=\s*(\d+)",log)]
    directions = re.findall(r"Direction\s*=\s*(\w+)",log)
    noises = list(map(float,re.findall(r"Noise\s*=\s*([0-9.eE+-]+)",log)))
    need(dims==[cap]*4 and directions==["forward","backward"]*2 and noises==[0.]*4,
         "unexpected block2 sweeps")
    ab = {}
    for key in ("Time sweep","Teig","Teff","Tdm","Tsplt","Tmve"):
        values = re.findall(r"\b"+key+r"\s*=\s*([\d.]+)",log)
        need(len(values)==4,"missing block2 timer "+key)
        ab[key] = sum(map(float,values))
    sites = [(int(l),int(r),int(v),float(t)) for l,r,v,t in re.findall(
        r"Site\s*=\s*(\d+)-\s*(\d+).*?Ndav\s*=\s*(\d+).*?Tdav\s*=\s*([\d.]+)",log)]
    need(len(sites)==4*(2*n-1) and all(l+1==r for l,r,_,_ in sites),"block2 bond count")
    ab.update(Ndav=sum(v for _,_,v,_ in sites),Tdav=sum(t for _,_,_,t in sites),
              Tdav_three_central=sum(t for _,r,_,t in sites if abs(r-n)<=1))
    sweeps = json.loads(data["warm/spin/sweeps.json"])
    need(len(sweeps)==4,"Spin sweep count")
    spin = {}
    for name,k in (("all",None),("central",n//2)):
        records = [r for s in sweeps for r in s["records"] if k is None or r["k"]==k]
        spin[name] = {key:sum(r[key] for r in records) for key in ("time","env","setup","solve","napply")}
    return dict(ab=ab,spin=spin)


def review(receipt,repo=False):
    raw = Path(receipt).read_bytes()
    data = files_of(raw)
    job = data["job"].decode().strip()
    rev = json.loads(data["revision.json"])
    n = rev["N"]
    need(n in G and rev["g"]==G[n] and rev["node"]==NODE and rev["cores"]==16 and
         rev["mem_gib"]==MEM_GIB[n] and Path(receipt).name==f"{rev['tag']}-{job}.tar.gz",
         "unexpected deployment")
    source = verify_sources(data,rev,repo)
    alloc = allocation(data,job,n)
    parents = frozen(HIST)
    need(parents==read(HERE/"parents.json"),"different parent")
    reference = numerical_reference(n)
    solves,summary = {},{}
    for method in METHODS:
        solves[method],summary[method] = track(data,rev,job,n,method,parents[str(n)][method],source)
    order = ["spin","ab"] if n==8 or rev.get("reverse") else ["ab","spin"]
    changes_excluded = {"v0.4.0/scripts/spin5_t_warm/"+k for k in ("cluster.py","run.sbatch")}
    solver_inputs = {k:v for k,v in listed(data["staged.sha256"]).items()
                     if k not in changes_excluded and k!="revision.json"}
    solver_hash = hashdata(json.dumps(solver_inputs,sort_keys=True).encode())
    workers = [json.loads(data[f"logs/{job}-{phase}-{k}.json"]) for phase in ("solve","check")
               for k in order]
    need(all(a["finish"]<=b["start"] for a,b in zip(workers,workers[1:])),"wrong phase order")
    tests = pair_test(solves,[reference] if reference else [])
    refdiff = {method:{k:solves[method]["rows"][-1][k]-reference[k] for k in MATCH}
               for method in METHODS} if reference else None
    cross = {k:solves["spin"]["rows"][-1][k]-solves["ab"]["rows"][-1][k] for k in LIMIT}
    ratios = {}
    for phase in ("solve","total"):
        a,b = (summary[k][phase] for k in METHODS)
        ratios[phase] = dict(speedup=a["wall_s"]/b["wall_s"],saving=1-b["wall_s"]/a["wall_s"],
                             peak_ratio=b["peak_gib"]/a["peak_gib"])
    candidate = (n==10 and all(tests.values()) and ratios["total"]["saving"]>=0.20
                 and ratios["total"]["peak_ratio"]<=1.10)
    return dict(job=job,receipt_sha256=hashdata(raw),solver_inputs_sha256=solver_hash,
                revision=rev,order=order,allocation=alloc,
                reference=reference,reference_delta=refdiff,spin_minus_ab=cross,tests=tests,
                timers=sweep_timers(data,job,n,summary["ab"]["cap"]),
                ratios=ratios,candidate=candidate,**summary)


def compare_repeats(records):
    """Check provenance of a counterbalanced repeat and expose differences explicitly."""
    by_job = {r["job"]:r for r in records}
    need(len(by_job)==len(records),"duplicate job")
    for repeat in records:
        meta = repeat["revision"]
        if not meta.get("reverse"):
            continue
        first = by_job[meta["first_job"]]
        need(first["candidate"] and first["order"]==["ab","spin"] and
             repeat["order"]==["spin","ab"] and meta["N"]==first["revision"]["N"]==10 and
             meta["first_receipt"]==first["receipt_sha256"] and
             repeat["solver_inputs_sha256"]==first["solver_inputs_sha256"],
             "unqualified or changed reverse trial")
        delta = {}
        for key in METHODS:
            a,b = first[key],repeat[key]
            need(a["parent"]==b["parent"] and a["cap"]==b["cap"],"changed starting state")
            delta[key] = dict(
                observables={k:b["rounds"][-1][k]-a["rounds"][-1][k] for k in LIMIT},
                solve_s=b["solve"]["wall_s"]-a["solve"]["wall_s"],
                total_s=b["total"]["wall_s"]-a["total"]["wall_s"],
                peak_gib=b["total"]["peak_gib"]-a["total"]["peak_gib"])
        repeat["repeat_minus_first"] = delta
        repeat["same_cpus_as_first"] = first["allocation"]["cpus"]==repeat["allocation"]["cpus"]
        repeat["both_pass"] = repeat["candidate"] and first["candidate"]


def compact(rows):
    """One human-readable table row per method and measured job."""
    for record in rows:
        for method in METHODS:
            r = record[method]
            row = r["rounds"][-1]
            yield dict(N=record["revision"]["N"],g=record["revision"]["g"],job=record["job"],
                       method=method,order=record["order"].index(method)+1,M=r["cap"],
                       parent_job=r["parent"]["job"],parent_g=r["parent"]["g"],
                       all_tests=all(record["tests"].values()),**{k:row[k] for k in LIMIT},
                       **{"drift_"+k:v for k,v in r["drift"].items()},
                       max_transfer=max(map(abs,r["initial"]["difference"].values())),
                       max_check=max(map(abs,r["difference"].values())),
                       check_fraction=r["check"]["wall_s"]/r["total"]["wall_s"],
                       solve_cpu_fraction=r["solve"]["cpu_s"]/(16*r["solve"]["wall_s"]),
                       total_cpu_fraction=r["total"]["cpu_s"]/(16*r["total"]["wall_s"]),
                       speedup=record["ratios"]["total"]["speedup"] if method=="spin" else 1.,
                       peak_ratio=record["ratios"]["total"]["peak_ratio"] if method=="spin" else 1.,
                       **r["breakdown"],**{phase+"_"+k:v for phase in ("solve","check","total")
                                         for k,v in r[phase].items()})


def write(records,folder):
    for obj in records:
        print(obj["job"],"N",obj["revision"]["N"],"pass",all(obj["tests"].values()),
              "solve",round(obj["ratios"]["solve"]["speedup"],3),
              "total",round(obj["ratios"]["total"]["speedup"],3),
              "peak",round(obj["ratios"]["total"]["peak_ratio"],3),"candidate",obj["candidate"])
    if folder:
        buf = io.StringIO(newline="")
        rows = list(compact(records))
        writer = csv.DictWriter(buf,list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        products = {"summary.json":json.dumps(records,ensure_ascii=False,allow_nan=False,indent=1)+"\n",
                    "comparison.csv":buf.getvalue()}
        for name,body in products.items():
            p = Path(folder)/name
            if p.exists():
                need(p.read_bytes()==body.encode("utf8"),"existing report differs "+name)
            else:
                with p.open("xb") as f:
                    f.write(body.encode("utf8"))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("receipts",type=Path,nargs="*")
    p.add_argument("--repo",action="store_true",help="compare deployed inputs to Git archives")
    p.add_argument("--tables",action="store_true",help="write missing tables or check existing bytes")
    opts = p.parse_args()
    paths = opts.receipts or list(PROOFS.glob("transfer*.tar.gz"))
    need(paths,"no receipts")
    records = sorted((review(path,opts.repo) for path in paths),
                     key=lambda x:(x["revision"]["N"],int(x["job"])))
    compare_repeats(records)
    write(records,PROOFS if opts.tables else None)
    need(all(all(x["tests"].values()) for x in records),"physical comparison failed")
