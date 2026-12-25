"""Offline audit of the noisy single-site A/B schedules. Never loads a wave function."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import re

from fixed import (G,INDEX,LIMIT,NODES,ORDERS,PROOFS,ROLES,TARGET,THREADS,
                   check_initial,frozen,need,read)
from dispatch14 import archive,files_of,hashdata,remote
from audit import listed
from trial import charge_delta
from policy import response


REV = "6d6bba898af3f8361cb18f4aa649c59914fa2044"
OBS = ("E","slope","L2","C2")
FILES = dict(six="six-a-44814.tar.gz",j="current14-a-44815.tar.gz",t="stress14-a-44816.tar.gz")


def parent(role,session):
    source,_,_ = frozen(role,PROOFS/"parents")
    if session=="six":
        a = read(INDEX)["6"][role]
        cfg = dict(source["cfg"],N=6,g=G[6],stack_gib=2,adaptive_ceiling=2*a["M"])
        return dict(a,target_M=2*a["M"],target_g=G[6],cfg=cfg)
    return source


def seconds(span):
    days,_,clock = span.rpartition("-")
    h,m,s = map(int,clock.split(":"))
    return 86400*int(days or 0)+3600*h+60*m+s


def job_inputs(data,job,session,repo):
    rev = json.loads(data["revision.json"])
    node = NODES[session]
    mem = 12 if session=="six" else 224
    order = list(ORDERS[session])
    root = remote(rev["tag"])
    need(rev["sha"]==REV and rev["session"]==session and rev["node"]==node and
         rev["g"]==(G[6] if session=="six" else TARGET) and rev["order"]==order and
         rev["mem_gib"]==mem and rev["cores"]==THREADS and
         rev["tag"]+"-"+job+".tar.gz"==FILES[session],"job identity")
    staged = listed(data["staged.sha256"])
    need(staged["revision.json"]==hashdata(data["revision.json"]) and
         len(staged)==rev["files"]+1,"source digests")
    if repo:
        raw,tree = archive(REV)
        need(hashdata(raw)==rev["archive_sha256"] and len(tree)==rev["files"] and
             all(staged[k]==hashdata(v) for k,v in tree.items()),"different recorded source")
    for status,suffix in (("RUNNING","start"),("COMPLETED","final")):
        meta = dict(x.split("=",1) for x in data[f"logs/{job}.{suffix}"].decode().split() if "=" in x)
        need(meta["JobId"]==job and meta["JobState"]==status and meta["Restarts"]=="0" and
             meta["WorkDir"]==root and meta["NodeList"]==node and meta["CPUs/Task"]=="32"
             and meta["ReqB:S:C:T"]=="0:0:*:1" and meta["MinMemoryNode"]==f"{mem}G"
             and meta["ExitCode"]=="0:0","Slurm allocation")
    avail = int(re.search(rb"MemAvailable:\s+(\d+)",data["logs/memory.txt"])[1])/2**20
    disk = int(data["logs/storage.txt"].splitlines()[-1].split()[3])/2**20
    need(b"State=IDLE" in data["node.txt"] and avail>mem and disk>200,"resource precheck")
    log = data[f"logs/repeat-{job}.out"].decode()
    pieces = log.split("\nPHYSICAL_CORES ")[1:]
    need(len(pieces)==len(order) and log.rstrip().endswith("FINISHED "+job) and
         all(msg not in log for msg in ("Traceback","skipping damaged","not converged")),
         "incomplete worker log or solver warning")
    pins = [json.loads(part.splitlines()[0]) for part in pieces]
    pin = pins[0]
    cpus = pin["cpus"]
    need(all(x==pin for x in pins) and pin["host"].split(".")[0]==node and
         pin["task"]==len(set(cpus))==len(cpus)==len(set(pin["siblings"]))==THREADS and
         set(cpus)<=set(pin["allowed"]),"changed affinity")
    for cpu,pair in zip(cpus,pin["siblings"]):
        need(set(map(int,pair.split(","))).intersection(cpus)=={cpu},"SMT collision")
    return dict(node=node,cpus=cpus,job=job,order=order,physical=THREADS,slurm_cpus=int(meta["NumCPUs"]),
                slurm_s=seconds(meta["RunTime"]),mem_gib=mem,available_gib=avail,disk_gib=disk,
                tag=rev["tag"],source=rev["sha"]),dict(zip(order,pieces)),staged


def local_work(log,row,n):
    """Separate each printed sweep so noise and bond dimensions can be cross-checked."""
    pieces = re.split(r"(?m)^Sweep\s*=\s*",log)[1:]
    need(len(pieces)==2,"missing sweep")
    dot = row["dot"]
    seq = list(range(2*n-dot+1))
    out = []
    for i,part in enumerate(pieces):
        info = re.match(r"(\d+)\s*\|\s*Direction\s*=\s*(\w+)\s*\|\s*Bond dimension\s*=\s*(\d+)"
                        r"\s*\|\s*Noise\s*=\s*([\d.e+-]+)\s*\|\s*Dav threshold\s*=\s*([\d.e+-]+)",part)
        need(info and int(info[1])==i and info[2]==("forward","backward")[i]
             and int(info[3])==row["M"] and float(info[4])==row["noise"][i] and
             float(info[5])==1e-14,"changed noise, tolerance, cap or direction")
        updates = re.findall(r"Site\s*=\s*(\d+)(?:-\s*(\d+))?\s*\.\.\s*Mmps\s*=\s*(\d+)"
                             r"\s+Ndav\s*=\s*(\d+).*?Tdav\s*=\s*([\d.]+)\s+T\s*=\s*([\d.]+)",part)
        need([int(u[0]) for u in updates]==(seq if i==0 else seq[::-1]) and
             all((u[1]=="" if dot==1 else int(u[1])==int(u[0])+1) for u in updates),
             "site order or dot")
        mid = [u for u in updates if int(u[0])>=n-3 and int(u[1] or u[0])<=n+2]
        need(len(mid)==7-dot,"central interval")
        stats = {k:float(re.search(r"\b"+k+r"\s*=\s*([\d.]+)",part)[1])
                 for k in ("Teig","Teff","Tdm","Tsplt","Tmve","Time sweep")}
        dw = float(re.search(r"\bDW\s*=\s*([\d.e+-]+)",part)[1])
        need(math.isclose(dw,row["discarded"][i],rel_tol=1.e-5,abs_tol=1.e-20),"different DW")
        out.append(dict(**stats,Ndav=sum(int(u[3]) for u in updates),moves=len(updates),
                        local_max=max(int(u[2]) for u in updates),central_Ndav=sum(int(u[3]) for u in mid),
                        central_s=sum(float(u[5]) for u in mid),centre_dav_s=sum(float(u[4]) for u in mid)))
    return out


def gate(role,row,prev):
    """Independent implementation. A one-site return can never count as a strict round."""
    _,_,l,c = ROLES[role]
    labels = abs(row["L2"]-l)<.01 and abs(row["C2"]-c)<.01
    eligible = prev is not None and prev["dot"]==row["dot"]==2 and prev["M"]==row["M"]
    drift = abs(row["E"]-prev["E"]) if eligible else None
    return dict(drift=drift,labels=labels,stable=bool(eligible and drift<=LIMIT and labels))


def measures(row):
    need(abs(row["norm"]-1.)<1e-8 and all(math.isfinite(row[key]) for key in OBS),
         "nonfinite readout or norm")


def comparison(x,y):
    return {k:y[k]-x[k] for k in OBS}


def maximum(support):
    return max(sum(sect.values()) for sect in support["cuts"].values())


def costs(data,tag,session,allocation):
    job = allocation["job"]
    root = remote(allocation["tag"])+"/v0.4.0/scripts"
    t = json.loads(data[f"logs/{job}-{tag}.json"])
    cmd = [root+"/cal14/pin.py",root+"/jt_repeat14/solve.py",session,tag]
    need(t["job"]==job and t["command"]==cmd and t["stage"]==tag and t["cores"]==THREADS and
         t["node"]==allocation["node"] and t["returncode"]==0 and t["elapsed"]>0 and
         0<t["cpu_s"] and abs(t["finish"]-t["start"]-t["elapsed"])<.1 and
         0<t["peak_kib"]<allocation["mem_gib"]*2**20,"invalid timing")
    trace = [x.split() for x in data[f"logs/{job}-{tag}.rss"].splitlines()]
    need(trace and all(t["start"]-.01<=float(ts)<=t["finish"]+.01 and int(rss)>=0
                       for ts,rss,hwm in trace),"invalid RSS timestamps")
    return dict(start=t["start"],finish=t["finish"],wall_s=t["elapsed"],cpu_s=t["cpu_s"],
                physical_core_h=t["elapsed"]*THREADS/3600,slurm_cpu_h=t["elapsed"]*allocation["slurm_cpus"]/3600,
                peak_gib=t["peak_kib"]/2**20,sampled_gib=max(int(z[1]) for z in trace)/2**20,
                utilization=t["cpu_s"]/t["elapsed"]/THREADS)


def track(data,tag,session,allocation,log,staged):
    role,mode = tag
    p = parent(role,session)
    n = p["cfg"]["N"]
    sector,penalty,_,_ = ROLES[role]
    channel = {"j":"current","t":"stress"}[role]
    def get(name):
        return json.loads(data[f"runs/{tag}/{name}.json"])
    record = get("result")
    rows = record["rows"]
    transfer = get("transfer")
    measures(transfer["measured"])
    need(transfer==record["transfer"] and
         check_initial(p,transfer["measured"])==transfer["difference"],"initial state mismatch")
    expect = dict(problem="ab-repeat14-v1",job=allocation["job"],session=session,tag=tag,
                  source=hashdata(data["staged.sha256"]),revision=REV,N=n,g=p["target_g"],
                  M=p["target_M"],parent=p,channel=channel,sector=sector,penalty=penalty,
                  threads=THREADS,nroots=1)
    need(get("identity")==record["identity"]==expect,"wrong identity or parent")
    modules = record["modules"]
    need(all(path in staged for path in modules.values()) and
         all(modules["fsdmrg."+key]==f"v0.3.0/fsdmrg/{key}.py"
             for key in ("paired","checkpoint","ab","model","run","verify_state","ed")),
         "modules outside snapshot")
    path = f"runs/{tag}/checkpoints/"
    segments = log.split("\nBEGIN ")[1:]
    need(len(segments)==len(rows) and f"\nDONE {tag} {len(rows)}\n" in log and
         len([k for k in data if k.startswith(path) and k.endswith("/COMPLETE")])==len(rows),
         "incomplete rounds")
    before = get("support-0")
    need(before["side"]=="right" and set(before["cuts"])==set(map(str,range(2,2*n-1))),
         "unexpected canonical support")
    init = before
    history = []
    prev = None
    lower = transfer["elapsed"]
    for i,(part,row) in enumerate(zip(segments,rows),1):
        measures(row)
        dot = 1 if mode=="b" and i==1 else 2
        noise = [1e-7 if i==1 else 0.,0.]
        seed = p["seed"]+9+i
        m = p["target_M"]
        need(part.startswith(f"{tag} {i} DOT {dot} NOISE {noise} M {m} SEED {seed}\n") and
             row["sweeps"]==2*i and row["M"]==m and row["dot"]==dot and
             row["seed"]==seed and row["noise"]==noise and row["actual"]>0 and
             row["aux"]==row["E"]+penalty*row["C2"] and len(row["discarded"])==2 and
             len(row["aux_min"])==2 and all(len(e)==1 for e in row["aux_min"]),
             "wrong rung, objective or schedule")
        expect_gate = gate(role,row,prev)
        need(all(row[k]==v for k,v in expect_gate.items()) and row["stable"]==(i==len(rows)),
             "stopped early or continued past convergence")
        sealed = get(f"round-{i}")
        prefix = path+f"generation_{i:08d}/"
        raw = data[prefix+"manifest.json"]
        meta = json.loads(raw)
        st = meta["state"]
        target = f"< U1F={2*n} SU2={sector[0]} SU2={sector[1]} U1={sector[2]} >"
        need(sealed["row"]==row and meta["identity"]==expect and meta["progress"]==dict(rows=rows[:i])
             and meta["schema"]==1 and meta["generation"]==f"generation_{i:08d}" and
             "KET-mps_info.bin" in meta["files"] and
             sealed["manifest"]==hashdata(raw)==data[prefix+"COMPLETE"].decode() and
             st["target"]==target and st["nroots"]==1 and st["n_sites"]==2*n and
             st["dot"]==2 and st["center"]==0,"inconsistent checkpoint")
        after = get(f"support-{i}")
        delta = charge_delta(before,after)
        note = local_work(part.split("\nBATCH ")[0],row,n)
        measured = row["dmrg_s"]+row["measure_s"]+row["convert_s"]+sealed["checkpoint_s"]
        need(sealed["elapsed"]>=lower+measured-.001,"impossible cumulative cost")
        summary = dict(i=i,**row,checkpoint_s=sealed["checkpoint_s"],elapsed=sealed["elapsed"],
                       cpu_s=sealed["cpu_s"],peak_gib=sealed["peak_kib"]/2**20,
                       bond_max=maximum(after),support=delta,steps=note,
                       Ndav=sum(z["Ndav"] for z in note),Teig=sum(z["Teig"] for z in note),
                       central_s=sum(z["central_s"] for z in note),manifest=sealed["manifest"])
        history.append(summary)
        prev,before,lower = row,after,sealed["elapsed"]
    cost = costs(data,tag,session,allocation)
    need(lower<=record["elapsed"]<=cost["wall_s"]+.01 and
         record["cpu_s"]<=cost["cpu_s"]+.01 and record["peak_kib"]/2**20<=cost["peak_gib"]+.001,
         "missing startup or shutdown")
    for k in ("dmrg_s","measure_s","checkpoint_s","convert_s","Ndav","Teig","central_s"):
        cost[k] = sum(r[k] for r in history)
    cost["initial_s"] = transfer["elapsed"]
    cost["initial_readout_s"] = transfer["measure_s"]
    cost["wall_to_six_s"] = history[2]["elapsed"] if len(history)>=3 else None
    cost["post_six_s"] = history[-1]["elapsed"]-history[2]["elapsed"] if len(history)>3 else 0.
    cost["outside_rounds_s"] = cost["wall_s"]-history[-1]["elapsed"]
    return dict(tag=tag,job=allocation["job"],N=n,g=p["target_g"],nrounds=len(rows),
                transfer=transfer,initial_bond=maximum(init),cost=cost,history=history,
                final={k:prev[k] for k in (*OBS,"drift","labels","stable","sweeps")})


def paired(data,tracks,role):
    x,y = [tracks[role+k] for k in ("a","b")]
    def support(a,i):
        return json.loads(data[f"runs/{a['tag']}/support-{i}.json"])
    need(support(x,0)==support(y,0),"different initial support")
    init = comparison(x["transfer"]["measured"],y["transfer"]["measured"])
    need(max(map(abs,init.values()))<1.e-8,"different initial states")
    same = []
    for i,(a,b) in enumerate(zip(x["history"],y["history"]),1):
        same.append(dict(sweeps=i*2,difference=comparison(a,b),wall_delta_s=b["elapsed"]-a["elapsed"],
                         support=charge_delta(support(x,i),support(y,i))))
    final = comparison(x["final"],y["final"])
    if x["N"]==6:
        need(max(map(abs,final.values()))<1e-7,"N6 small-case equivalence")
    return dict(transfer=init,same_round=same,final=final,
                final_support=charge_delta(support(x,x["nrounds"]),support(y,y["nrounds"])),
                relative_change={k:y["cost"][k]/x["cost"][k]-1 for k in
                                 ("wall_s","peak_gib","cpu_s","dmrg_s","Ndav","Teig")},
                seconds_saved=x["cost"]["wall_s"]-y["cost"]["wall_s"])


def audit(session,repo=False,raw=None):
    if raw is None:
        raw = (PROOFS/FILES[session]).read_bytes()
    data = files_of(raw)
    job = data["job"].decode().strip()
    alloc,logs,src = job_inputs(data,job,session,repo)
    tracks = {}
    last = 0
    for tag,log in logs.items():
        t = track(data,tag,session,alloc,log,src)
        need(last<=t["cost"]["start"],"overlapping trials")
        last = t["cost"]["finish"]
        tracks[tag] = t
    need(sum(q["cost"]["wall_s"] for q in tracks.values())<=alloc["slurm_s"]+2,
         "Slurm time too short")
    results = {r:paired(data,tracks,r) for r in ("jt" if session=="six" else session)}
    return dict(file=FILES[session],sha256=hashdata(raw),allocation=alloc,tracks=tracks,
                B_minus_A=results)


def reference(role):
    """Independent historical DMRG job on the identical parent, never the timed baseline."""
    from fixed import PLAN,digest
    tag,phase,channel,_,plan = PLAN[role]
    p = parent(role,role)
    root = PROOFS/"reference"/tag/channel
    source = read(root/"result.json")
    i = source["identity"]
    need(i["phase"]==tag and i["role"]==channel and i["plan"]==plan and
         i["parent"]==f"{phase}/{channel}" and i["parent_digest"]==p["manifest"] and
         i["sector"]==ROLES[role][0] and i["penalty"]==ROLES[role][1] and
         i["source"]==p["source"] and i["g"]==TARGET and i["N"]==14 and i["M"]==[16000]
         and i["seed"]==p["seed"] and i["threads"]==THREADS,"historical baseline identity")
    rows = source["rows"]
    gen = root/"checkpoints"/f"generation_{len(rows):08d}"
    meta = read(gen/"manifest.json")
    need(meta["identity"]==i and meta["progress"]["rows"]==rows and
         digest(gen/"manifest.json")==source["manifest"]==(gen/"COMPLETE").read_text("ascii"),
         "historical checkpoint")
    obs = []
    for n,r in enumerate(rows,1):
        need(r==read(root/f"round-{n}.json") and r["M"]==16000 and r["sweeps"]==n*2
             and r["budget"]==LIMIT and r["noise"]==[1e-7 if n==1 else 0.,0.],
             "historical schedule")
        obs.append(dict(E=r["energy"][0],slope=r["slope"][0],L2=r["L2"][0],C2=r["C2"][0]))
    return dict(observations=obs,job=i["job"],status=rows[-1]["action"],
                result_sha256=digest(root/"result.json"))


def joint(tracks):
    totals = {}
    for arm in "ab":
        j,t = (tracks[k+arm] for k in "jt")
        a,b = j["cost"],t["cost"]
        totals[arm] = dict(jt_response=response(j["final"],t["final"]),
                           serial_s=a["wall_s"]+b["wall_s"],
                           parallel_projection_s=max(a["wall_s"],b["wall_s"]),
                           max_worker_gib=max(a["peak_gib"],b["peak_gib"]),
                           sum_of_worker_peaks_gib=a["peak_gib"]+b["peak_gib"],
                           physical_core_h=a["physical_core_h"]+b["physical_core_h"],
                           cpu_s=a["cpu_s"]+b["cpu_s"])
    a,b = totals.values()
    totals["B_minus_A"] = {k:b[k]-a[k] for k in a if k!="jt_response"}
    totals["B_minus_A"]["jt_response"] = {k:b["jt_response"][k]-x for k,x in a["jt_response"].items()}
    return totals


def summaries(sessions):
    out = {}
    for size,which in ((6,["six"]),(14,["j","t"])):
        if set(which)<=sessions.keys():
            tracks = {k:v for key in which for k,v in sessions[key]["tracks"].items()}
            out[size] = joint(tracks)
    return out


def products(results):
    payload = {"sessions":results,"joint":summaries(results)}
    for role in "jt":
        if role not in results:
            continue
        old = reference(role)
        for tag,rec in results[role]["tracks"].items():
            rec["delta_from_historical_same_round"] = [comparison(x,y)
                for x,y in zip(old["observations"],rec["history"])]
        results[role]["historical"] = old
    yield "summary.json",json.dumps(payload,indent=1,allow_nan=False)+"\n"
    rows,tracks = [],[]
    for group in results.values():
        for tag,r in group["tracks"].items():
            key = dict(N=r["N"],g=r["g"],job=r["job"],arm=tag)
            tracks.append(dict(**key,**r["final"],**r["cost"]))
            for step in r["history"]:
                cols = {k:v for k,v in step.items()
                        if not isinstance(v,(dict,list)) and k!="manifest"}
                f,b = step["steps"]
                rows.append(dict(**key,**cols,**step["support"],noise_forward=step["noise"][0],
                                 DW_forward=step["discarded"][0],DW_backward=step["discarded"][1],
                                 M_forward=f["local_max"],M_backward=b["local_max"],
                                 Ndav_forward=f["Ndav"],Ndav_backward=b["Ndav"],
                                 Teig_forward=f["Teig"],Teig_backward=b["Teig"]))
    for name,items in (("tracks.csv",tracks),("rounds.csv",rows)):
        out = io.StringIO()
        table = csv.DictWriter(out,fieldnames=items[0].keys(),lineterminator="\n")
        table.writeheader()
        table.writerows(items)
        yield name,out.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",action="store_true",help="re-create the submitted Git archive")
    parser.add_argument("--only",choices=tuple(FILES),help="inspect a single receipt")
    parser.add_argument("--write",action="store_true",help="create new tables, never overwrite")
    args = parser.parse_args()
    need(not (args.only and args.write),"do not publish a partial run")
    records = {}
    for key in ([args.only] if args.only else FILES):
        records[key] = rec = audit(key,args.repo)
        print(key,rec["sha256"])
        for name,r in rec["tracks"].items():
            print(name,r["final"],r["cost"]["wall_s"],r["cost"]["peak_gib"])
    if args.only:
        return
    for name,buf in products(records):
        out = PROOFS/name
        if args.write and not out.exists():
            with out.open("xb") as handle:
                handle.write(buf.encode())
        need(out.read_bytes()==buf.encode(),"changed "+name)
    print("verified",summaries(records))


if __name__=="__main__":
    main()
