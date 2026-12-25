"""End-to-end J/T measurements. Each mode includes two full returns and its own check."""
from pathlib import Path
import argparse
import csv
import io
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from policy import BASE,ROLES,TOL,need,close
from trial import audit,hashdata
from warm_report import read_all

OUT=BASE/"jt_combined"
REV="12811ab1e1a651247c73855c607d09e4687890b6"
CASES=("cr6a-44907","cr8a-44908","cr10a-44909")
LIMITS=dict(H=1.e-6,L2=1.e-6,C2=1.e-6,P=1.e-5)


def verify_track(run,x,old):
    scalar=run.endswith("r")
    measure="read_error" if scalar else "qr_error"
    need(measure in x and ("qr_error" in x)!=scalar and
         all(abs(v)<TOL for v in x[measure].values()),"wrong check or mismatch")
    diff={k:x["measured"][k]-old["measured"][k] for k in LIMITS}
    return diff,close(diff,LIMITS)


def details(n,r,prior):
    rev=r["revision"]
    need(rev["sha"]==REV and rev["group"]=="combined" and rev["N"]==n==prior["revision"]["N"] and
         prior["revision"]["parents"]==rev["parents"] and prior["revision"]["g"]==rev["g"] and
         set(r["tracks"])=={role+mode for role in ROLES for mode in ("22a","22r")},"wrong trial")
    group=r["variants"]["22r"]
    tracks,phases=[],[]
    for run,x in r["tracks"].items():
        error,passes=verify_track(run,x,prior["tracks"][run])
        measured=x["measured"]
        common=dict(N=n,g=rev["g"],job=r["job"],run=run,mode=run[1:],role=run[0])
        method="means" if run.endswith("r") else "full_qr"
        tracks.append(dict(**common,method=method,manifest=x["rounds"][-1]["manifest"],
                           first_s=x["first"]["wall_s"],strict_s=x["strict"]["wall_s"],
                           solve_s=x["solve"]["wall_s"],read_s=x["check"]["wall_s"],
                           total_s=x["total"]["wall_s"],reserved_h=x["total"]["reserved_core_h"],
                           peak_gib=x["total"]["peak_gib"],read_peak=x["check"]["peak_gib"],
                           actual=x["rounds"][-1]["actual"],**{k:measured[k] for k in LIMITS},
                           slope=measured["slope"],drift=x["drift"]["E"],
                           check_error=max(map(abs,x.get("qr_error",x.get("read_error")).values())),
                           prior=prior["job"],repeat=passes,**{"repeat_"+k:v for k,v in error.items()}))
        for phase in ("first","strict","check"):
            worker=x[phase]
            z=x["rounds"][int(phase=="strict")] if phase!="check" else None
            local=z["local"] if z else {}
            phases.append(dict(**common,phase=phase,wall_s=worker["wall_s"],cpu_s=worker["cpu_s"],
                               avg_cores=worker["cpu_s"]/worker["wall_s"],
                               cpu_fraction=worker["cpu_s"]/(16*worker["wall_s"]),
                               peak_gib=worker["peak_gib"],dmrg_s=z["dmrg_s"] if z else None,
                               **{k:local.get(k) for k in ("Ndav","Tdav","center_Ndav","center_Tdav","Teig","Tdm")}))
    total=sum(x["total_s"] for x in tracks)
    need(total<=r["allocation"]["slurm_s"]+1,"outside allocation")
    job=dict(N=n,job=r["job"],prior=prior["job"],receipt=r["receipt_sha256"],slurm_s=r["allocation"]["slurm_s"],
             worker_sum_s=total,peak_gib=max(t["peak_gib"] for t in tracks),
             requested_gib=r["allocation"]["mem_gib"],cores=16,
             reserved_h=r["allocation"]["slurm_s"]*16/3600)
    reliable=group["physics"] and group["support"] and group["peak_ok"]
    faster=all(q["ratios"]["total"]["saving"]>0 for q in group["by_role"].values())
    passed=group["material"] and faster
    row=dict(N=n,job=r["job"],physics=group["physics"],support=group["support"],memory=group["peak_ok"],
             both_faster=faster,reproduces_prior=all(t["repeat"] for t in tracks),
             size_pass=reliable,material=passed,F_shift=group["response_delta"]["F"],
             dF_shift=group["response_delta"]["dF"])
    for role in ROLES:
        comparison=group["by_role"][role]
        row.update({role+"_"+k:v for k,v in comparison["delta"].items()})
        row[role+"_peak_ratio"]=comparison["ratios"]["total"]["peak_ratio"]
        row[role+"_saving"]=comparison["ratios"]["total"]["saving"]
    for stage in ("first","strict","solve","check","total"):
        for mode in ("22a","22r"):
            t=group["points"][mode][stage]
            row[mode+"_"+stage]=t["wall_s"]
            row[mode+"_"+stage+"_peak"]=t["peak_gib"]
        row[stage+"_saving"]=group["ratios"][stage]["saving"]
    for mode in ("22a","22r"):
        subset=[x for x in phases if x["mode"]==mode]
        row[mode+"_cpu_fraction"]=sum(x["cpu_s"] for x in subset)/(16*sum(x["wall_s"] for x in subset))
        row[mode+"_dmrg_s"]=sum(x["dmrg_s"] or 0 for x in subset)
    row["dmrg_saving"]=1-row["22r_dmrg_s"]/row["22a_dmrg_s"]
    row["check_saved_s"]=row["22a_check"]-row["22r_check"]
    row["solve_saved_s"]=row["22a_solve"]-row["22r_solve"]
    return job,row,tracks,phases


def replay(count=3):
    need(count in (1,2,3),"N=6 then 8 then 10")
    rows=dict(jobs=[],comparisons=[],tracks=[],phases=[])
    before=read_all()
    for n,name,old in zip((6,8,10),CASES[:count],before):
        record=audit(OUT/(name+".tar.gz"),True)
        job,summary,tracks,phases=details(n,record,old)
        rows["jobs"].append(job)
        rows["comparisons"].append(summary)
        rows["tracks"].extend(tracks)
        rows["phases"].extend(phases)
    need(all(x["size_pass"] for x in rows["comparisons"][:-1]),"smaller size failed")
    return rows


def verify(write=False):
    data=replay()
    for k,rows in data.items():
        out=io.StringIO()
        w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        raw=out.getvalue().encode()
        target=OUT/(k+".csv")
        if write and not target.exists():
            with target.open("xb") as stream:
                stream.write(raw)
        need(target.read_bytes()==raw,"different "+k)
        print(k,len(rows),hashdata(raw))
    for x in data["comparisons"]:
        print(x["job"],x["solve_saving"],x["check_saving"],x["total_saving"],x["material"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    flags=parser.add_mutually_exclusive_group()
    flags.add_argument("--json",action="store_true")
    flags.add_argument("--write",action="store_true")
    args=parser.parse_args()
    if args.json:
        print(json.dumps(replay(),allow_nan=False))
    else:
        verify(args.write)
