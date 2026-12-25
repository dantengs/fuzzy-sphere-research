"""Review small T trials on immutable receipts. No solver imports or live input paths."""
import csv
import hashlib
import json
from pathlib import Path
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"calibration"))
from resources import load,require,write_csv


def read(p):
    return json.loads(p.read_text())


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def davids(log,n):
    """Parse printed per-site timings and Davidson counts, preserving round boundaries."""
    current,results = [],{}
    site = re.compile(r"Site =\s+(\d+)-\s*\d+ .*Ndav =\s+(\d+) .*Tdav =\s*(\S+) T =\s*(\S+)")
    for line in log.read_text().splitlines():
        x = site.search(line)
        if x:
            i,niter,tdav,dt = x.groups()
            current.append((int(i),int(niter),float(tdav),float(dt)))
        if line.startswith("TRIAL "):
            _,size,key,index,*rest = line.split()
            order = list(range(2*n-1))
            require(int(size)==n and [r[0] for r in current]==order+order[::-1],"incomplete single sweep")
            name = key,int(index)
            require(name not in results,"unexpected repeated record")
            results[name] = dict(ndav=sum(r[1] for r in current),max_dav=max(r[1] for r in current),
                                 tdav_s=sum(r[2] for r in current),sites_s=sum(r[3] for r in current))
            current = []
    require(not current,"trailing incomplete sweep")
    return results


def checks(n,step,reference):
    lam,eta = step["lam"],step["eta"]
    r = step["energy"]+lam*step["C2"]+eta*step["L2"]
    require(abs(r-step["aux"])<1e-12 and abs(r-6*eta-step["shifted"])<1e-12,"wrong penalty")
    require(step["norm_error"]<1e-8 and step["L2"]>=6-1e-8 and step["C2"]>=-1e-8,
            "bad norm or forbidden label")
    return dict(E=step["energy"],dE=step["energy"]-reference,L2=step["L2"],C2=step["C2"],
                above2_upper=min(1.,max(0.,(step["L2"]-6)/6)),
                nonsinglet_upper=min(1.,max(0.,step["C2"]/2)),
                M=step["M"],actual=step["actual"],lambda_C=lam,eta=eta,noise=step["noise"][0],
                space=step.get("space",16),threshold=step.get("threshold",1e-14),max_dw=max(step["dw"]),
                solver_s=step["dmrg_s"],measure_s=step["measure_s"])


def review(base,refs):
    rounds,runs,jobs = [],[],[]
    parents = {}
    for group in ("pilot","wide","tolerance"):
        folder = base/group
        entries = load(folder)
        require(len(entries)==2,"missing size")
        for job,_,_,_,stages in entries:
            jobs.append(job)
            key = job["job"]
            trial = folder/("trial-"+key)
            n = int(job["name"][-1])
            require(n in (6,8),"out-of-scope system")
            extra = davids(folder/"logs"/(job["name"]+"-"+key+".out"),n)
            expected = ({"start","base","soft","angular","both","noise","raise"} if group=="pilot"
                        else {"direct","relax","pulse","space","medium"} if group=="wide"
                        else {"loose","mild"})
            require({s["stage"] for s in stages}==expected,"missing contrast")
            for s in stages:
                tag = s["stage"]
                raw = read(trial/(tag+".json"))
                ident = raw["identity"]
                require(raw["variant"]==tag and ident["sector"]==[0,0,4] and
                        ident["target"]=="stress" and ident["N"]==n and ident["g"]==refs[n][0] and
                        ident["threads"]==job["ncores"] and ident["source"]==sha(base/"pilot/inputs.sha256")
                        and raw.get("stage_source",ident["source"])==sha(folder/"inputs.sha256"),
                        "wrong identity")
                require(max(g["gate"]["gate_residual"] for g in raw["gates"].values())<1e-11,
                        "inaccurate operator")
                if tag=="start":
                    require(n not in parents,"duplicate cold start")
                    parents[n] = (ident,raw["parent"],raw["parent_sha"])
                    rows = [raw["parent"]]
                else:
                    require(parents[n]==(ident,raw["parent"],raw["parent_sha"]) and
                            raw["restore_delta"]<1e-8,"not the same state")
                    rows = raw["rows"]
                    last = rows[-1]
                    require([r["idx"] for r in rows]==[1,2] and last["M"]==ident["high"] and
                            last["lam"]==8. and last["eta"]==0. and last["noise"]==[0.,0.] and
                            last.get("space",16)==16 and last.get("threshold",1e-14)==1e-14,
                            "not the same finishing round")
                pair = []
                for step in rows:
                    record = dict(job=key,N=n,variant=tag,index=step["idx"],
                                  **checks(n,step,refs[n][1]),**extra.pop((tag,step["idx"])))
                    rounds.append(record)
                    pair.append(record)
                if tag!="start":
                    prep = sum(g["elapsed"] for k,g in raw["gates"].items() if k!="penalty8w0")
                    a,b = pair
                    runs.append(dict(job=key,N=n,variant=tag,first_M=a["M"],lambda_C=a["lambda_C"],
                                eta=a["eta"],noise=a["noise"],space=a["space"],threshold=a["threshold"],
                                first_dE=a["dE"],first_L2=a["L2"],first_C2=a["C2"],
                                final_dE=b["dE"],final_L2=b["L2"],final_C2=b["C2"],
                                first_s=a["solver_s"],last_s=b["solver_s"],extra_MPO_s=prep,
                                ndav=a["ndav"]+b["ndav"],max_dav=max(a["max_dav"],b["max_dav"]),
                                tdav_s=a["tdav_s"]+b["tdav_s"],
                                two_rounds_s=sum(q["solver_s"]+q["measure_s"] for q in pair)+prep,
                                worker_s=s["elapsed"],peak_GiB=s["peak_kib"]/2**20,
                                restore_delta=raw["restore_delta"]))
            require(not extra,"extra log records")
    require(len(rounds)==54 and len(runs)==26,"wrong number of trials")
    return rounds,runs,jobs


def cold(data,refs):
    folder = data/"cold"
    rounds,records,jobs = [],[],[]
    weights = dict(cold8=8.,cold2=2.,cold1=1.,coldhalf=.5)
    for job,_,_,_,stages in load(folder):
        jobs.append(job)
        n = int(job["name"][-1])
        key = job["job"]
        extra = davids(folder/"logs"/(job["name"]+"-"+key+".out"),n)
        require({s["stage"] for s in stages}==set(weights),"incomplete cold contrast")
        initial = None
        for s in stages:
            tag = s["stage"]
            trial = read(folder/("trial-"+key)/(tag+".json"))
            ident = trial["identity"]
            require(trial["variant"]==tag and ident["N"]==n and ident["g"]==refs[n][0] and
                    ident["sector"]==[0,0,4] and ident["source"]==sha(folder/"inputs.sha256") and
                    trial["stage_source"]==ident["source"] and job["ncores"]==ident["threads"],
                    "wrong cold identity")
            shared = (ident,trial["parent_sha"],trial["initial_files"])
            if initial is None:
                initial = shared
            require(initial==shared and len(shared[2])>2*n,"different random states")
            require(max(g["gate"]["gate_residual"] for g in trial["gates"].values())<1e-11,
                    "operator mismatch")
            rows = [trial["parent"],*trial["rows"]]
            require([x["idx"] for x in rows]==[0,1,2] and
                    [x["M"] for x in rows]==[ident["M"],ident["M"],ident["high"]] and
                    [x["lam"] for x in rows]==[weights[tag],weights[tag],8.] and
                    [x["noise"] for x in rows]==[[1e-5,1e-6],[0.,0.],[0.,0.]] and
                    all(x["threshold"]==1e-14 and x["eta"]==0. and x["space"]==16 for x in rows),
                    "different cold schedule")
            group = []
            for step in rows:
                record = dict(job=key,N=n,variant=tag,index=step["idx"],
                              **checks(n,step,refs[n][1]),**extra.pop((tag,step["idx"])))
                rounds.append(record)
                group.append(record)
            a,b,c = group
            setup = sum(g["elapsed"] for k,g in trial["gates"].items() if k!="penalty8w0")
            work = [p["solver_s"]+p["measure_s"] for p in group]
            records.append(dict(job=key,N=n,lam=weights[tag],hash=trial["parent_sha"],
               dE2=a["dE"],L2_2=a["L2"],C2_2=a["C2"],dE4=b["dE"],L2_4=b["L2"],C2_4=b["C2"],
               dE6=c["dE"],L2_6=c["L2"],C2_6=c["C2"],Ndav4=a["ndav"]+b["ndav"],
               tdav4=a["tdav_s"]+b["tdav_s"],dmrg4=a["solver_s"]+b["solver_s"],
               extra_MPO_s=setup,to4_s=setup+sum(work[:2]),to6_s=setup+sum(work),
               worker_s=s["elapsed"],peak_GiB=s["peak_kib"]/2**20))
        require(not extra,"extra cold records")
    require(len(rounds)==24 and len(records)==8,"missing cold run")
    return rounds,records,jobs


def main(data,out):
    with (data/"small_convergence/reference.csv").open() as f:
        refs = {int(x["N"]):(float(x["g"]),float(x["E_stress"])) for x in csv.DictReader(f)}
    rounds,runs,jobs = review(data/"t_angular",refs)
    extra,records,others = cold(data/"t_angular",refs)
    out.mkdir()
    for name,rows in (("rounds",rounds+extra),("runs",runs),("cold",records),("jobs",jobs+others)):
        write_csv(out/(name+".csv"),rows)
    print("PASS",len(rounds+extra),len(runs),len(records),len(jobs+others),
          max(x["restore_delta"] for x in runs))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
