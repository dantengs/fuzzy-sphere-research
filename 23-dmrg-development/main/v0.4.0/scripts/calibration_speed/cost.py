"""Timings and signed observable shifts on public trajectories. No new solves."""
from datetime import datetime
from pathlib import Path
import re
import sys

from lift import receipts
from budget import read
from match import need, summary
from resources import write_csv

ORDER = ("vacuum","current","stress","S")
WEIGHT = (1,-3,2,0)
OWNER = ("pair","current","stress","pair")


def worker(folder,job):
    logs = folder/"logs"
    line, = (logs/f"{job}.final").read_text().splitlines()
    keys = dict(re.findall(r"(?:^|\s)([a-zA-Z/]+)=([^\s]*)",line.split(" Command=")[0]))
    need(keys["JobState"]=="COMPLETED" and keys["ExitCode"]=="0:0" and keys["JobId"]==str(job),
         "incomplete job")
    t0,t1 = (datetime.fromisoformat(keys[k]) for k in ("StartTime","EndTime"))
    seconds = (t1-t0).total_seconds()
    count = int(keys["CPUs/Task"])
    stages = [read(p) for p in sorted(logs.glob(f"{job}-*.json"))]
    need(stages and all(s["returncode"]==0 and s["job"]==str(job) and s["cores"]==count and
                        s["node"]==keys["BatchHost"] for s in stages),"task identity")
    return dict(name=keys["JobName"],job=job,node=keys["BatchHost"],seconds=seconds,
                cores=count,core_h=seconds*count/3600,worker_s=sum(s["elapsed"] for s in stages),
                cpu_s=sum(s["cpu_s"] for s in stages),wait4_peak_GiB=max(s["peak_kib"] for s in stages)/2**20)


def prefix(folder,pt,role):
    record = read(folder/pt/f"N10-{role}"/"result.json")["records"]
    job, = {r["job"] for r in record}
    data = worker(folder,job)
    need(data["name"]==f"g10-{pt}-{role}" and data["cores"]==16 and
         [s["M"] for s in record]==[1000,2000,4000,6000,6000] and
         [len(s["aux_sweeps"]) for s in record]==[12,12,12,12,2],
         "bad cold schedule")
    def sum_s(rows):
        return sum(s["dmrg_s"]+s["measure_s"] for s in rows)
    low = sum_s(record[:3])
    tail = sum_s(record[3:])
    return dict(**data,point=pt,role=role,first_36=low,last_14=tail,all_sweeps=low+tail,
                extra_h=tail*data["cores"]/3600,last_two_s=record[-1]["dmrg_s"])


def snapshots(old,new):
    """A held channel is evaluated at the new g without relaxing its wavefunction."""
    change = new["g"]-old["g"]
    fixed = {k:old["energy"][k]+change*old["slope"][k] for k in ORDER}
    out = []
    for held in ((),("pair",),("current",),("stress",),("pair","current"),("pair","current","stress")):
        energies = [fixed[k] if role in held else new["energy"][k] for role,k in zip(OWNER,ORDER)]
        slopes = [(old if role in held else new)["slope"][k] for role,k in zip(OWNER,ORDER)]
        modeled = summary(new["g"],energies,slopes)
        contributions = [w*(modeled["energy"][k]-new["energy"][k]) for k,w in zip(ORDER,WEIGHT)]
        need(abs(sum(contributions)-(modeled["F"]-new["F"]))<1e-12, "bad F reconstruction")
        out.append(dict(g=new["g"],held=" ".join(held) or "none",R=modeled["R"],Delta_S=modeled["Delta_S"],
                        dR=modeled["R"]-new["R"],dDelta=modeled["Delta_S"]-new["Delta_S"],
                        dF_abs=sum(map(abs,contributions))))
    return out


def main(root,out):
    out.mkdir(exist_ok=True,parents=True)
    src = root/"calibration_speed"/"points"
    receipts(src)
    raw = root/"fastg"/"raw"
    receipts(raw)
    prefix_rows = [prefix(src/"full",p,r) for p in ("lo","hi") for r in ("current","stress")]
    write_csv(out/"cold.csv",prefix_rows)
    models = []
    for fine in (("lo","hi"),("lo",),("hi",),()):
        t = [r["first_36"]+(r["last_14"] if r["point"] in fine else 0) for r in prefix_rows]
        models.append(dict(fine=" ".join(fine) or "none",four_parallel_s=max(t),
                           two_parallel_s=max(sum(t[::2]),sum(t[1::2])),physical_core_h=sum(t)*16/3600))
    write_csv(out/"schedules.csv",models)
    a,b = [read(raw/"n10"/x/"report.json") for x in ("a","b")]
    c = read(src/"step/score.json")
    need(a["next_g"]==b["point"]["g"] and b["forecast"]==c["point"]["g"], "wrong trajectory")
    responses, jobs, gates = [],[],[]
    for label,first,last,folder,ids in (("AB",a,b,raw,(44426,44427,44428)),
                                      ("BC",b,c,src/"step",(44449,44450,44451))):
        w = [worker(folder,i) for i in ids]
        end = [s["seconds"] for s in w]
        need(all(item["name"].endswith("-"+role) for item,role in zip(w,("current","stress","pair"))),
             "wrong role order")
        baseline = max(end)
        gates.append(dict(path=label,J=end[0],T=end[1],pair=end[2],critical_s=baseline,
                          max_gain_pair_only_s=baseline-max(end[:2]),
                          core_h=sum(r["core_h"] for r in w)))
        jobs += [dict(path=label,**r) for r in w]
        for row in snapshots(first["point"],last["point"]):
            held = row["held"].split()
            active = [j for j,owner in zip(w,("current","stress","pair")) if owner not in held]
            responses.append(dict(path=label,**row,observed_workers=len(active),
                             active_max_s=max((r["seconds"] for r in active),default=0.),
                             core_h=sum(r["core_h"] for r in active)))
    write_csv(out/"warm.csv",jobs)
    write_csv(out/"critical.csv",gates)
    write_csv(out/"fixed.csv",responses)
    print("COLD",models)
    print("WARM",gates)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
