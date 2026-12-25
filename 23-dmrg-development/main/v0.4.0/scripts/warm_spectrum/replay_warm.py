"""Same-g four-state replay. Only the endpoints determine a proposed Hermite root."""
import argparse
import csv
import io
import json
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

BASE=Path(__file__).resolve().parents[2]
PAIR=BASE/"tools/pair_transfer/audit_support.py"
OUT=BASE/"results_cluster/warm_spectrum"
sys.path[:0]=[str(BASE/"scripts"/p) for p in ("jt_onesite","sweep_budget")]
from trial import audit,PROOFS
from warm_report import read_all
from records import ten,Sample
from replay import curve,solve
from budget import LABELS,need,summary

N=10
HI=.9441
LO=.9431
POLICIES={"threshold":("22a","22r"),"onesite":("22","12")}


def doublets(policy):
    # These isolated CLI readers carry different historical modules named
    # compare.py. Keep them in separate interpreters, sharing only JSON.
    value=subprocess.check_output([sys.executable,"-I","-S","-B",str(PAIR),
                                   "--series-json",policy])
    d=json.loads(value)
    jobs=[j for j in d["jobs"] if j["N"]==N]
    job,=jobs
    workers={r["mode"]:r for r in d["workers"] if r["N"]==N}
    comparisons=[r for r in d["comparisons"] if r["N"]==N]
    need([(r["baseline"],r["mode"]) for r in comparisons]==[("a1",policy+"2"),("a4",policy+"3")],
         "not a paired trial")
    result={}
    for mode,w in workers.items():
        rows=[x for x in d["rounds"] if x["job"]==job["job"] and x["mode"]==mode]
        need(w["job"]==job["job"] and w["g"]==HI and w["parent_g"]==LO and w["M"]==3000 and
             w["parent_job"]=="44299" and w["threads"]==16 and
             len(rows)>=2 and rows[-1]["stable"] and rows[-1]["action"]=="finish" and
             all(r["N"]==N and r["g"]==HI and r["M"]==3000 and r["labels"] for r in rows),
             "unexpected pair measurement")
        result[mode]=dict(work=w,rows=rows)
    return result,comparisons,job["receipt"]


def channels():
    t=read_all()[-1]
    s=audit(PROOFS/"single10-b-44789.tar.gz",True)
    need(t["job"]=="44877" and s["job"]=="44789" and
         t["revision"]["parents"]==s["revision"]["parents"] and
         t["variants"]["22r"]["physics"] and all(s["tests"].values()),"not the expected J/T sources")
    return {"threshold":t,"onesite":s}


def direct(pair,jt,mode,stage):
    need(stage in ("first","final") and jt["revision"]["N"]==N and jt["revision"]["g"]==HI
         and jt["allocation"]["cores"]==16,"not a common endpoint")
    i=0 if stage=="first" else -1
    p=pair["rows"][i]
    need(p["g"]==HI and p["N"]==N and p["M"]==3000 and p["labels"] and
         p["reconstruction"]<1e-8,"pair labels or coupling")
    j,t=[jt["tracks"][k+mode] for k in ("j","t")]
    x,y=[v["rounds"][i]["final"] for v in (j,t)]
    need(all(z["rounds"][i]["cap"]==6000 and z["label_pass"] and z["drift_pass"]
             and max(map(abs,z["qr_error"].values()))<1e-8 for z in (j,t)) and
         max(abs(x["L2"]-2),abs(y["L2"]-6),abs(x["C2"]-3),abs(y["C2"]))<.01,"J/T mismatch")
    e=[p["energy0"],x["E"],y["E"],p["energy1"]]
    s=[p["slope0"],x["slope"],y["slope"],p["slope1"]]
    obs=summary(HI,e,s)
    need(abs(obs["F"]-(e[0]-3*e[1]+2*e[2]))<1e-12 and
         abs(obs["Delta_S"]-2*(e[3]-e[0])/(e[1]-e[0]))<1e-12,"energy convention")
    return Sample(obs,True,{})


def costs(pair,jt,mode):
    w=pair["work"]
    j,t=[jt["tracks"][k+mode] for k in ("j","t")]
    wall=[w["wall_s"],j["total"]["wall_s"],t["total"]["wall_s"]]
    peak=[w["peak_mib"]/1024,j["total"]["peak_gib"],t["total"]["peak_gib"]]
    # Only net sweeps are available by prefix for all three channels.
    first=w["first_sweep_s"]+sum(k["rounds"][0]["dmrg_s"] for k in (j,t))
    return dict(pair_s=wall[0],J_s=wall[1],T_s=wall[2],serial_sum_s=sum(wall),
                longest_worker_s=max(wall),first_net_sum_s=first,
                worker_core_h=16*sum(wall)/3600,max_worker_gib=max(peak))


def compatible(cross,jt,kind,change_pair,change_jt):
    if change_pair and not (cross["physics"] and cross["memory"]):
        return False
    if not change_jt:
        return True
    r=jt["variants"]["22r"] if kind=="threshold" else jt
    return (r.get("support",True) and all(all(abs(delta[k])<=lim for k,lim in
                (("E",1e-6),("L2",1e-6),("C2",1e-6),("slope",1e-5))) and
            r["by_role"][role]["ratios"]["total"]["peak_ratio"]<=1.05
            for role in ("j","t") for delta in (r["by_role"][role]["delta"],)))


def predict(anchor,high):
    need(anchor.labels and high.labels and [x.point["g"] for x in (anchor,high)]==[LO,HI],
         "unlabeled or mixed endpoints")
    f=curve((LO,HI),"both",reference=(anchor,high))
    root,status=solve((LO,HI),f)
    need(status=="inside" and root is not None,"no unique interior root")
    return root,f


def fit(policies=("c","d","e")):
    lo=ten("lo")
    need(lo.point["jobs"]==dict(pair="44299",current="44295",stress="44297"),"wrong low anchor")
    jt=channels()
    fits=[]
    for policy in policies:
        pairs,comparisons,receipt=doublets(policy)
        for index,cross in enumerate(comparisons,1):
            for kind,record in jt.items():
                control,alternative=POLICIES[kind]
                basic=pairs[cross["baseline"]]
                strict=direct(basic,record,control,"final")
                b,_=predict(lo,strict)
                m=strict.point
                baseline=costs(basic,record,control)["serial_sum_s"]
                for change_pair,change_jt in ((False,False),(True,False),(False,True),(True,True)):
                    pairmode=cross["mode" if change_pair else "baseline"]
                    single=alternative if change_jt else control
                    p=pairs[pairmode]
                    common=dict(pair_trial=policy,order=index,JT_trial=kind,
                                pair_job=cross["job"],pair_mode=pairmode,JT_job=record["job"],JT_mode=single,
                                pair_changed=change_pair,JT_changed=change_jt,
                                pair_receipt=receipt,JT_receipt=record["receipt_sha256"])
                    ok=compatible(cross,record,kind,change_pair,change_jt)
                    cost=costs(p,record,single)
                    for stage in ("first","final"):
                        direct_point=direct(p,record,single,stage)
                        high=direct_point.point
                        root,f=predict(lo,direct_point)
                        info=dict(**common,stage=stage,comparable_final=stage=="final" and ok,
                                  g=HI,F=high["F"],dF=high["dF"],R=high["R"],Delta_S=high["Delta_S"],
                                  local_g_R=HI-high["R"]/high["dR"],
                                  g_Hermite=root["g"],S_Hermite=root["Delta_S"],
                                  **{k:high["energy"][k] for k in LABELS},
                                  **{"d_"+k:high["slope"][k] for k in LABELS},
                                  delta_g=root["g"]-b["g"],delta_S_root=root["Delta_S"]-b["Delta_S"],
                                  delta_R_fixed=high["R"]-m["R"],delta_S_fixed=high["Delta_S"]-m["Delta_S"])
                        fits.append((info,f,root,high,cost,baseline))
    return fits


def frozen(fits):
    selected=[(i,r,h) for i,_,r,h,_,_ in fits if i["pair_trial"]=="c" and
              not i["pair_changed"] and i["JT_mode"]=="22r" and i["stage"]=="final"]
    need([i["pair_mode"] for i,_,_ in selected]==["a1","a4"] and
         selected[0][1:]==selected[1][1:] and all(i["comparable_final"] for i,_,_ in selected),
         "missing reverse agreement")
    i,root,hi=selected[0]
    from confirm import TASKS
    need(i["pair_job"]=="44883" and i["JT_job"]=="44877" and
         i["pair_receipt"]=="cd0b3ba61bdf73e412f7f7c6a51061c4c43f7e07368783ba1e74ebe455ed4cd0" and
         i["JT_receipt"]=="b63c51acf0bd8891bd612c7cb5ce21db98336a6f5ffd9b43e1e3a956d5e78bb0" and
         abs(root["g"]-TASKS[10][0])<1e-14 and abs(root["Delta_S"]-2.8312076719705583)<1e-13,
         "does not reproduce frozen plan")
    return dict(low=ten("lo").point,high=hi,proposal=root,
                right={k:i[k] for k in ("pair_job","pair_mode","JT_job","JT_mode","pair_receipt","JT_receipt")})


def tables(policies=("c","d","e"),proposals=None):
    # Finish constructing *all* curves before loading the independent confirmation.
    fits=fit(policies)
    if proposals is not None:
        proposals.update(frozen(fits))
    confirm=ten("confirm")
    ref=ten("hi")
    need(confirm.labels and ref.labels and LO<confirm.point["g"]<HI and ref.point["g"]==HI,
         "wrong reference")
    check=confirm.point
    rows,costs=[],[]
    for info,f,root,high,cost,baseline in fits:
        predicted=f(check["g"])
        if info["stage"]=="final":
            keys=("pair_trial","order","JT_trial","pair_job","pair_mode","JT_job","JT_mode",
                  "pair_changed","JT_changed","comparable_final")
            costs.append(dict(**{k:info[k] for k in keys},**cost,saving=1-cost["serial_sum_s"]/baseline))
        info.update(g_confirm=check["g"],estimated_minus_confirm_g=root["g"]-check["g"],
                    S_confirm=check["Delta_S"],R_confirm=check["R"],
                    R_prediction_error=predicted["R"]-check["R"],
                    S_prediction_error=predicted["Delta_S"]-check["Delta_S"],
                    S_root_minus_confirm=root["Delta_S"]-check["Delta_S"],
                    high_R_minus_archive=high["R"]-ref.point["R"],
                    high_S_minus_archive=high["Delta_S"]-ref.point["Delta_S"])
        rows.append(info)
    return dict(spectra=rows,costs=costs)


def verify(write=False):
    proposals={}
    data=tables(proposals=proposals)
    target=OUT/"proposed.json"
    raw=(json.dumps(proposals,sort_keys=True,indent=2,allow_nan=False)+"\n").encode()
    if write and not target.exists():
        target.parent.mkdir(exist_ok=True)
        with target.open("xb") as stream:
            stream.write(raw)
    need(raw==target.read_bytes(),"different proposal")
    print("proposal",sha256(raw).hexdigest())
    for key,rows in data.items():
        stream=io.StringIO()
        w=csv.DictWriter(stream,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        data=stream.getvalue().encode()
        target=OUT/(key+".csv")
        if write and not target.exists():
            target.parent.mkdir(exist_ok=True)
            with target.open("xb") as f:
                f.write(data)
        need(data==target.read_bytes(),"changed "+key)
        print(key,len(rows),sha256(data).hexdigest())


if __name__=="__main__":
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true")
    ap.add_argument("--pair-reader",type=Path,default=PAIR,help="verified sibling branch, before integration")
    args=ap.parse_args()
    PAIR=args.pair_reader.resolve(strict=True)
    verify(args.write)
