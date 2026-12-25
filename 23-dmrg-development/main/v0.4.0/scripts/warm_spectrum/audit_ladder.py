"""Cold basis and schedule contrasts. Keep all diagnostic states distinct from the frozen result."""
from pathlib import Path
import argparse
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import audit_confirm as cold
from budget import contributions
from spectral_control.decision import classify,require

OUT=cold.OUT.parent/"cold_ladder"
PAIRS=(("raised_a","fixed_a","schedule_a"),("raised_b","fixed_b","schedule_b"),
       ("fixed_b","fixed_a","basis_fixed"),("raised_b","raised_a","basis_raised"))
TOL={"energy":1e-6,"slope":1e-5,"L2":1e-6}


def contrast(a,b):
    return {k:max(abs(x-y) for x,y in zip(a[k],b[k])) for k in TOL}


def summarize(job,n,tag,timing,rows):
    caps,seed=cold.start(n,tag)
    last=rows[-1]
    q=classify("pair",rows,caps[-1])
    require(len(rows)==3 and [x["M"] for x in rows]==[caps[0],caps[-1],caps[-1]] and
            q["eligible"]==(last["action"]=="finish"),"unmatched six-sweep history")
    return dict(job=job,N=n,g=last["g"],tag=tag,seed=seed,initial_cap=caps[0],final_cap=caps[-1],
                eligible=q["eligible"],drift=q["drift"],max_L2=q["L2_error"],**timing,
                sweep_s=sum(r["dmrg_s"] for r in rows),measure_s=sum(r["measure_s"] for r in rows),
                first_s=rows[0]["dmrg_s"],last_s=last["dmrg_s"])


def records(path,n):
    f=cold.unpack(path.read_bytes())
    tag,job=path.name.removesuffix(".tar.gz").split("-")
    require(f["job"].decode().strip()==job and tag==f"la{n}a","wrong ladder receipt")
    cold.sources(f,n,tag,ladder=True)
    wall,times,edges=cold.allocation(f,job,tag,n,ladder=True)
    workers,tracks,history={},{},[]
    require(len(edges)==(12 if n<=8 else 0),"number of full-chain comparisons")
    for k in cold.LADDERS:
        plan=json.loads(f[f"logs/{k}/plan.json"])
        cold.check_plan(plan,n,f,k)
        rows=tracks[k]=cold.track(f,"pair",plan,job)
        workers[k]=summarize(job,n,k,times[k+"-pair"],rows)
        for i,r in enumerate(rows):
            history.append(dict(N=n,job=job,tag=k,after_sweeps=2*i+2,M=r["M"],g=r["g"],action=r["action"],
                                drift=r["drift"],dmrg_s=r["dmrg_s"],measure_s=r["measure_s"],
                                **{key+str(j):r[key][j] for key in TOL for j in (0,1)},
                                aux0=r["energy"][0]+8*r["L2"][0],aux1=r["energy"][1]+8*r["L2"][1]))
    bill=dict(N=n,g=cold.TASKS[n][0],job=job,receipt=cold.sha(path.read_bytes()),slurm_s=wall,
              reserved_core_h=wall*cold.TASKS[n][5]/3600,eligible=all(w["eligible"] for w in workers.values()),
              peak_gib=max(t["peak_gib"] for t in times.values()),max_edge_err=max((x for v in edges for x in v),default=None))
    return bill,workers,tracks,history


def differences(bill,w,t):
    for trial,reference,kind in PAIRS:
        x,y=w[trial],w[reference]
        a,b=t[trial][-1],t[reference][-1]
        ratios=contrast(a,b)
        peak=x["peak_gib"]/y["peak_gib"]
        yield dict(N=bill["N"],g=bill["g"],job=bill["job"],comparison=kind,trial=trial,reference=reference,
                   **ratios,peak_ratio=peak,saving=1-x["wall_s"]/y["wall_s"],
                   sweep_saving=1-x["sweep_s"]/y["sweep_s"],
                   dE0=a["energy"][0]-b["energy"][0],dES=a["energy"][1]-b["energy"][1],
                   dL0=a["L2"][0]-b["L2"][0],dLS=a["L2"][1]-b["L2"][1],
                   energy_equivalent=x["eligible"] and y["eligible"] and all(ratios[k]<=v for k,v in TOL.items()),
                   memory=peak<=1.05)


def fixed_singles(bill,workers,tracks):
    n=bill["N"]
    j,_,base,ref=cold.inspect(cold.OUT/(cold.CASES[(n-6)//2]+".tar.gz"),n)
    if not j["eligible"]:
        return []
    proposal=cold.locked_prediction() if n==10 else None
    stats=[]
    for k,rows in tracks.items():
        if not workers[k]["eligible"]:
            continue
        point=cold.point(dict(ref,pair=rows))
        require(point["g"]==base["g"] and point["energy"]["current"]==base["energy"]["current"] and
                point["energy"]["stress"]==base["energy"]["stress"],"single roots changed")
        d=contributions(k,point,base)
        term,=[q for q in d if q["observable"]=="Delta_S"]
        stats.append(dict(N=n,job=bill["job"],single_job=j["job"],g=point["g"],tag=k,
                          F=point["F"],R=point["R"],Delta_S=point["Delta_S"],
                          S_minus_frozen=point["Delta_S"]-proposal["Delta_S"] if proposal else None,
                          S_minus_cold=term["signed_error"],R_minus_cold=point["R"]-base["R"],
                          vacuum_term=term["vacuum"],S_term=term["S"]))
    return stats


def tables(paths):
    require(1<=len(paths)<=3,"N=6 then 8 then 10")
    data=dict(jobs=[],workers=[],history=[],contrasts=[],fixed_singles=[])
    for n,path in zip(cold.TASKS,paths):
        bill,w,t,h=records(path,n)
        data["jobs"].append(bill)
        data["workers"].extend(w.values())
        data["history"].extend(h)
        data["contrasts"].extend(differences(bill,w,t))
        data["fixed_singles"].extend(fixed_singles(bill,w,t))
    return data


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts",nargs="+",type=Path)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    records_all=tables(args.receipts)
    for key,rows in records_all.items():
        if len(args.receipts)==3 and rows:
            cold.write_table(OUT/(key+".csv"),rows,args.write)
    for j in records_all["jobs"]:
        print(j)
    for x in records_all["contrasts"]:
        print(x["N"],x["comparison"],x["energy"],x["L2"],x["slope"],x["peak_ratio"],x["saving"])
