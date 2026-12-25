"""Read timing receipts, transfer identities and solver verdicts without running a solver."""
from pathlib import Path
from statistics import mean
import sys

from lift import receipts
from budget import read
from match import need
from resources import load, write_csv


def frozen(base):
    folder = base/"frozen"
    jobs = load(folder)
    result = []
    for job,*_ in jobs:
        job_id = job["job"]
        row = read(folder/f"read-{job_id}.json")
        need(row["job"]==job_id and row["reverse"]==(row["gen"]==1) and max(row["errors"].values())<1e-8
             and row["threads"]==job["ncores"] and row["batch_tiles"]>0,"wrong boundary")
        rates = {k:mean(v["seconds"]) for k,v in row["rows"].items()}
        need(all(v>0 for v in rates.values()),"negative times")
        result.append(dict(job=job_id,N=row["n"],generation=row["gen"],rev=row["reverse"],
                           g=row["g"],moved=row["g"]!=row["g0"],threads=row["threads"],
                           restore_s=row["elapsed_init"],baseline_s=rates["baseline"],
                           fast_s=rates["edge"],direct_s=rates["no_slope"],
                           read_speedup=rates["baseline"]/rates["edge"],
                           max_error=max(row["errors"].values()),E=row["errors"]["E"],
                           slope=row["errors"]["slope"],L2=row["errors"]["L2"],
                           process_peak_GiB=job["peak_kib"]/2**20,core_h=job["physical_core_s"]/3600))
    need(len(result)==5,"unexpected number of restores")
    return result


def quotients(base):
    """Apply the fixed-state formula offline to recorded, shifted boundary values."""
    raw = base.parent/"fastg/raw"
    receipts(raw)
    results = []
    for job in ("44459","44476"):
        moved = read(base/f"frozen/read-{job}.json")
        n = moved["n"]
        previous = read(raw/f"n{n}/b/report.json")
        old = previous["rows"][0]
        original = read(raw/f"n{n}/b/pair/result.json")
        need(original["identity"]==moved["identity"] and original["rows"][-1]==old and
             moved["g"]==previous["forecast"] and moved["g0"]==old["g"] and
             moved["gen"]==len(original["records"]), "wrong parent")
        energy,ell = moved["rows"]["no_slope"]["values"]
        ref = moved["rows"]["baseline"]["values"][1]
        h = moved["g"]-old["g"]
        guard = 32*sys.float_info.epsilon*max([1.,*map(abs,energy+old["energy"])])
        need(abs(h)*1e-8>guard, "step too small for quotient")
        for i,label in enumerate(("vacuum","S")):
            slope = (energy[i]-old["energy"][i])/h
            checks = dict(parent_error=abs(slope-old["slope"][i]),reference_error=abs(slope-ref[i]),
                          angular_error=abs(ell[i]-old["L2"][i]))
            need(max(checks.values())<1e-8,"quotient not justified")
            results.append(dict(job=job,N=n,root=label,step=h,slope=slope,**checks))
    return results


def live(base):
    folder = base/"live"
    jobs = load(folder)
    result = []
    for job,*_ in jobs:
        key = job["job"]
        row = read(folder/f"test-{key}.json")
        spec = row["identity"]
        need(spec["job"]==key and spec["N"] in (6,8) and [p["rev"] for p in row["rows"]]==[True,False],
             "missing cold direction")
        for trial in row["rows"]:
            errs = trial["errors"]
            need(max(errs.values())<1e-8,"failed live test")
            result.append(dict(job=key,N=spec["N"],gen=trial["gen"],rev=trial["rev"],M=spec["cap"],
                               step_s=trial["step"],baseline_s=trial["baseline"],fast_s=trial["fast"],
                               direct_s=trial["direct"],transfer_s=trial["transfer"],
                               method=trial["transfer_method"],max_live=errs["live"],max_aux=errs["aux"],
                               max_restore=errs["restored"],max_same=errs["same"],max_move=errs["changed"],
                               process_peak_GiB=job["peak_kib"]/2**20))
    need(len(result)==4,"wrong number of active measurements")
    return result


def main(root,out):
    base = root/"calibration_speed"
    receipts(base/"preflight")
    need(read(base/"preflight/logs/44484-live.json")["returncode"]==1,"lost startup failure")
    write_csv(out/"boundary.csv",frozen(base))
    write_csv(out/"in_place.csv",live(base))
    write_csv(out/"quotients.csv",quotients(base))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
