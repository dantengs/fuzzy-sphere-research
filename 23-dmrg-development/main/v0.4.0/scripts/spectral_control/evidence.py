"""Verify completed N14 DMRG measurements using the available logs and manifests."""
import json
from math import isfinite
from hashlib import sha256

from inputs import OLD,FINE,FINE_JOBS,JT,PAIR,G14,PARENTS,REVISION
from decision import classify,require


def verified(files,folder,doc,index):
    key = f"generation_{index:08d}"
    prefix = f"{folder}/checkpoints/{key}/"
    raw = files[prefix+"manifest.json"]
    digest = sha256(raw).hexdigest()
    require(files[prefix+"COMPLETE"].decode().strip()==digest,"bad completion marker")
    meta = json.loads(raw)
    require(meta["generation"]==key and meta["identity"]==doc["identity"],"wrong generation")
    if "progress" in meta:
        require(meta["progress"]["rows"]==doc["rows"][:index] and meta["state"]["dot"]==2 and
                meta["state"]["nroots"]==1 and meta["files"],"wrong AB checkpoint")
    else:
        require(meta["rev"]==(index%2==1) and len(meta["history"])==index,"wrong pair generation")
    return digest


def production(files,role,name,job,raised=False):
    root = FINE if raised else OLD
    folder = f"{root}/{name}/{role}"
    doc = json.loads(files[folder+"/result.json"])
    ident = doc["identity"]
    plan = files[f"{root}/{name}/plan.json"]
    require(ident["plan"]==sha256(plan).hexdigest() and ident["job"]==job and ident["role"]==role
            and ident["N"]==14 and ident["g"]==G14 and ident["threads"]==32,"wrong run identity")
    if raised:
        require(ident["revision"]==REVISION,"wrong N14 version")
    rows = doc["rows"]
    for i,row in enumerate(rows,1):
        require(row["g"]==G14 and row["M"]==ident["M"][-1] and row["sweeps"]==2*i and
                row==json.loads(files[f"{folder}/round-{i}.json"]),"edited round")
    marker = verified(files,folder,doc,len(rows)*(2 if role=="pair" else 1))
    require(doc["manifest"]==marker,"wrong terminal digest")
    if role!="pair":
        require(ident["sector"]==([2,0,2] if role=="current" else [0,0,4]) and
                ident["penalty"]==(0. if role=="current" else 8.),"wrong orbital or internal sector")
    return rows,ident,marker


def physical_cores(files,folder,job,output,count):
    raw = files[f"{folder}/logs/{job}.start"].decode()
    start = dict(p.split("=",1) for p in raw.split() if "=" in p)
    log = files[f"{folder}/logs/{output}-{job}.out"].decode()
    masks = [json.loads(s.split(" ",1)[1]) for s in log.splitlines() if s.startswith("PHYSICAL_CORES ")]
    require(start["JobId"]==job and start["ReqB:S:C:T"]=="0:0:*:1" and start["CPUs/Task"]=="32"
            and len(masks)==count and all(m==masks[0] for m in masks) and
            log.rstrip().endswith("FINISHED "+job),"missing affinity or exit marker")
    pin = masks[0]
    cpus = set(pin["cpus"])
    require(len(cpus)==len(set(pin["siblings"]))==32 and pin["host"].split(".")[0]==start["NodeList"]
            and all(len(set(map(int,b.split(",")))&cpus)==1 for b in pin["siblings"]),"physical CPUs")
    return start["NodeList"]


def cost(role,run,job,node,rows,seconds,cpu,peak,sweeps):
    require(all(isfinite(v) and v>0 for v in (seconds,cpu,peak)) and
            len(sweeps)==len(rows)>=3 and sum(sweeps)<=seconds+1.,"invalid process times")
    return dict(role=role,run=run,job=job,node=node,sweeps=rows[-1]["sweeps"],
                six_net_s=sum(sweeps[:3]),net_s=sum(sweeps),wall_s=seconds,cpu_s=cpu,
                reserved_core_h=seconds*32/3600,peak_gib=peak/2**20)


def repeat_ab(files,role,variant):
    """A and B are paired within each individual job. No manufactured Slurm finals."""
    initial,job = ("j","44815") if role=="current" else ("t","44816")
    folder = f"{JT}/{role}14-a"
    run = initial+variant
    path = f"{folder}/runs/{run}"
    node = physical_cores(files,folder,job,"repeat",2)
    doc = json.loads(files[path+"/result.json"])
    i = doc["identity"]
    cfg = i["parent"]["cfg"]
    require(i["N"]==14 and i["g"]==G14 and i["channel"]==role and i["tag"]==run and
            i["M"]==16000 and i["threads"]==32 and i["job"]==job and i["nroots"]==1 and
            i["penalty"]==(0. if initial=="j" else 8.) and i["sector"]==([2,0,2] if initial=="j" else [0,0,4])
            and cfg["threshold"]==1e-14 and cfg["keep_one"] and
            max(map(abs,doc["transfer"]["difference"].values()))<1e-8,"wrong repeat")
    rows = []
    for index,row in enumerate(doc["rows"],1):
        marker = verified(files,path,doc,index)
        stage = json.loads(files[f"{path}/round-{index}.json"])
        require(stage["row"]==row and stage["manifest"]==marker and row["sweeps"]==index*2 and
                row["dot"]==(1 if index==1 and variant=="b" else 2) and row["M"]==16000 and
                row["noise"]==[1e-7 if index==1 else 0.,0.] and abs(row["norm"]-1.)<1e-8,
                "AB schedule")
        obs = dict(row,g=G14,energy=[row["E"]])
        obs.update({k:[row[k]] for k in ("L2","C2","slope")})
        rows.append(obs)
        check = classify(role,rows,16000)
        require(check["eligible"]==row["stable"]==(index==len(doc["rows"])) and
                check["labels"]==row["labels"],"AB stopping mismatch")
    timing = json.loads(files[f"{folder}/logs/{job}-{run}.json"])
    require(timing["returncode"]==0 and timing["job"]==job and timing["node"]==node and
            timing["cores"]==32 and timing["stage"]==run,"wrong timing")
    bill = cost(role,run,job,node,rows,timing["elapsed"],timing["cpu_s"],timing["peak_kib"],
                [r["dmrg_s"] for r in rows])
    return rows,i["parent"],marker,bill


def repeat_pair(files,variant):
    job = "44817"
    run = "a1" if variant=="a" else "b2"
    path = f"{PAIR}/logs/{run}"
    node = physical_cores(files,PAIR,job,"path",1)
    doc = json.loads(files[path+"/result.json"])
    i = doc["identity"]
    require(i==json.loads(files[path+"/config.json"]) and i["job"]==job and i["role"]=="pair" and
            i["mode"]==run and i["N"]==14 and i["g"]==G14 and i["penalty"]==8 and i["cap"]==6000
            and i["tol"]==1.e-9 and i.get("first_tol",i["tol"])==(1.e-9 if variant=="a" else 1.e-6)
            and i["threads"]==32 and max(map(abs,doc["errors"].values()))<1e-8,"pair configuration")
    history = []
    rows = []
    times = []
    for index,row in enumerate(doc["rows"],1):
        require(json.loads(files[f"{path}/round-{index}.json"])==row and row["M"]==6000 and
                row["sweeps"]==index*2,"pair row")
        for step in (index*2-1,index*2):
            m = json.loads(files[f"{path}/generation_{step:08d}.json"])
            h = m["history"][-1]
            history.append(h)
            require(m["identity"]==i and history==m["history"] and h["cap"]==6000 and
                    h["direction"]==("right" if step%2 else "left") and len(h["records"])==13 and
                    all(max(r["residual"])<=(i.get("first_tol",i["tol"]) if index==1 else i["tol"])
                        and r["gram"]<=1e-10 for r in h["records"]),"pair sweep")
        times.append(history[-2]["elapsed"]+history[-1]["elapsed"])
        # Spin(5) singlet by construction, hence C2=0, not an independent measurement.
        rows.append(dict(row,g=G14,C2=[0.,0.],drift=row["changes"]["energy"] if index>1 else None))
        verdict = classify("pair",rows,6000)
        require(verdict["labels"]==row["labels"] and verdict["eligible"]==row["stable"]==
                (index==len(doc["rows"])),"pair stopping mismatch")
    timing = json.loads(files[path+"/cost.json"])
    bill = cost("pair",run,job,node,rows,timing["wall_s"],timing["cpu_s"],doc["peak_kib"],times)
    return rows,i["parent"],bill


def spectra(files,snap):
    """Use the actually verified parent of the refined job for each channel."""
    tracks = {name:{} for name in ("original","a","b","standard","fine")}
    markers,parents,bills = {},{},[]
    for variant in ("a","b"):
        for role in FINE_JOBS:
            if role=="pair":
                rows,parent,bill = repeat_pair(files,variant)
            else:
                rows,parent,marker,bill = repeat_ab(files,role,variant)
                if role=="stress" and variant=="a":
                    markers["44816"] = marker
            tracks[variant][role] = rows
            bills.append(bill)
            require(parents.setdefault(role,parent)==parent,"A and B do not start from the same state")
    for tag,role,job in PARENTS:
        rows,_,marker = production(files,role,tag,job)
        markers[job] = marker
        tracks["original"][role] = rows
        tracks["standard"][role] = rows if role!="stress" else tracks["a"]["stress"]
        jid = FINE_JOBS[role]
        fine,i,seal = production(files,role,"fine14",jid,True)
        item = next(s for s in snap["items"] if str(s["job"])==jid)
        require(i["parent_job"]==(job if role!="stress" else "44816") and
                i["parent_digest"]==markers[i["parent_job"]] and
                item["terminal"]==fine[-1] and item["rows"]==fine and item["checkpoint"]["sha"]==seal and
                sha256(files[f"{FINE}/fine14/{role}/result.json"]).hexdigest()==item["result_sha"],
                "mismatch between fine parent, result and handoff")
        tracks["fine"][role] = fine
    return tracks,bills
