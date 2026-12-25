"""Compare both first-round tolerances to a same-parent strict worker in each order."""
import argparse
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_transfer import BASE,OBS,emit,inspect,need,sha

OUT=BASE.parent/"pair_tolerance"
RUNS=("pa6-44795","pa8-44796","pa10-44799")
TOLERANCES={"energy":1.e-6,"slope":1.e-5,"L2":1.e-6}


def pairs(workers,rows,*,policy=None):
    w={r["mode"]:r for r in workers}
    groups=[("a1",policy+"2")] if policy else [("a1","x2","y3")]
    if workers[0]["N"]==10:
        groups.append(("a4",policy+"3") if policy else ("a6","x5","y4"))
    need(set(w)=={v for g in groups for v in g},"missing worker")
    need(len({(x["parent_manifest"],x["N"],x["g"],x["M"],x["job"],x["threads"])
              for x in workers})==1,"incompatible parent jobs")
    def values(k,final):
        r,=[x for x in rows if x["mode"]==k and (x["stable"] if final else x["sweeps"]==2)]
        return r
    for root,*variants in groups:
        a=w[root]
        for mode in variants:
            b=w[mode]
            result=dict(N=a["N"],job=a["job"],baseline=root,mode=mode,first_tol=b["first_tol"],
                        baseline_s=a["wall_s"],trial_s=b["wall_s"],wall_saving=1-b["wall_s"]/a["wall_s"],
                        peak_ratio=b["peak_mib"]/a["peak_mib"],
                        baseline_sweeps=a["sweeps"],trial_sweeps=b["sweeps"])
            passes=True
            for stage in ("first","final"):
                left,right=(values(key,stage=="final") for key in (root,mode))
                for k in OBS:
                    delta=max(abs(left[k+str(i)]-right[k+str(i)]) for i in (0,1))
                    result[stage+"_"+k]=delta
                    if stage=="final":
                        passes &= delta<=TOLERANCES[k]
            result["physics"]=passes
            result["memory"]=result["peak_ratio"]<=1.05
            yield result


def decisions(comparisons):
    for tol in (1.e-7,1.e-6):
        cases=[r for r in comparisons if r["first_tol"]==tol]
        big=[r for r in cases if r["N"]==10]
        need([x["N"] for x in cases]==[6,8,10,10],"missing order")
        old=sum(x["baseline_s"] for x in big)
        new=sum(x["trial_s"] for x in big)
        passed=all(x["physics"] and x["memory"] for x in cases)
        saving=1-new/old
        yield dict(first_tol=tol,N10_baseline_s=old/2,N10_trial_s=new/2,N10_saving=saving,
                   max_peak_ratio=max(x["peak_ratio"] for x in big),
                   max_final_energy=max(x["final_energy"] for x in big),
                   max_final_L2=max(x["final_L2"] for x in big),
                   max_final_slope=max(x["final_slope"] for x in big),
                   all_checks=passed,qualified=passed and saving>=.1 and all(x["wall_saving"]>0 for x in big))


def review(write=False):
    jobs,workers,rounds,diffs=[],[],[],[]
    for name in RUNS:
        job,w,r=inspect(OUT/(name+".tar.gz"),tolerances=True)
        need(name==job["tag"]+"-"+job["job"],"wrong job in file")
        jobs.append(job)
        workers.extend(w)
        rounds.extend(r)
        diffs.extend(pairs(w,r))
    need(len({j["sha"] for j in jobs})==1 and
         all(a["end"]<=b["start"] for a,b in zip(jobs,jobs[1:])),"different binaries or overlapping sizes")
    decision=list(decisions(diffs))
    for key,table in (("jobs",jobs),("workers",workers),("rounds",rounds),
                      ("comparisons",diffs),("decisions",decision)):
        raw=emit(table)
        path=OUT/(key+".csv")
        if write:
            with path.open("xb") as stream:
                stream.write(raw)
        need(path.read_bytes()==raw,"changed "+key)
        print(key,len(table),sha(raw))
    print(*decision,sep="\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    review(p.parse_args().write)
