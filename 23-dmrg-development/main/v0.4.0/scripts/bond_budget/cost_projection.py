"""Conditional time and peak RSS estimates, anchored to the original 32-core runs."""
import csv
import io
import math
from pathlib import Path
from statistics import median
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from budget import DEST,ROOT,G14,need,read,archive,provisional,forecast,match

ROLES=("pair","current","stress")
BASE=dict(zip(ROLES,(6000,16000,16000)))
RETURNS=dict(zip(ROLES,(5,3,4)))
PROCS=dict(pair=(44721,44792),current=(44618,),stress=(44710,))
WINDOW=dict(pair=(("priorp",2),("priorp",3),("recoverp",1)),
            current=(("priorj",1),("priorj",2),("priorj",3)),
            stress=(("retryt",1),("retryt",2)))


def table(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def workload(n,role):
    if role=="pair":
        return (n/14)**3  # sensitivity assumption, not an MPO-width measurement
    def work(k):
        return (2*k-1)*(1.5*k*k+4*k-5)
    return work(n)/work(14)


def anchor():
    jobs=table(ROOT/"calibration_n12/jobs.csv")
    rss=table(DEST/"observed/rss_sample.csv")
    need({int(r["job"]) for r in rss}==set(sum(PROCS.values(),())),"missing N14 trace")
    times=table(ROOT/"n10_jt/stages.csv")
    for role,small,big in (("pair","finalp","stablep"),("current","finalj","widerj"),
                           ("stress","finalt","widert")):
        def peak(stage):
            value,=[int(j["peak_kib"])/2**20 for j in jobs if j["phase"]==stage and j["role"]==role]
            return value
        observations=[read(DEST/"observed"/f"{phase}/{role}/round-{i}.json")
                      for phase,i in WINDOW[role]]
        need(all(x["g"]==G14 and x["M"]==BASE[role] and x["dmrg_s"]>0 and x["measure_s"]>0
                 for x in observations),"incompatible anchors")
        seconds=median(x["dmrg_s"]+x["measure_s"] for x in observations)
        ab0,ab1=peak(small),peak(big)
        u=max(int(r["hwm_kib"])/2**20 for r in rss if int(r["job"]) in PROCS[role])
        pm=math.log(ab1/ab0)/math.log(1.5)
        qm=math.log((u/ab1)/(4/3)**pm)/math.log(14/12)
        if role=="pair":
            pt=2.
        else:
            channel={"current":"J_mu","stress":"T_munu"}[role]
            a,b=[float(r["sweep_seconds"]) for r in times if r["state"]==channel
                 and r["nominal_M"] in ("4000","6000") and int(r["sweeps"])==12]
            pt=math.log(b/a)/math.log(1.5)
        yield dict(role=role,M14=BASE[role],round_s=seconds,RSS14_gib=u,
                   RSS12_low_gib=ab0,RSS12_high_gib=ab1,p_time=pt,p_mem=pm,q_mem=qm)


def estimate(n,m,cfg,pt=None):
    k=cfg["role"]
    need(n>=14 and m>0,"outside budget")
    ratio=m/cfg["M14"]
    hours=cfg["round_s"]/3600*workload(n,k)*ratio**(pt if pt is not None else cfg["p_time"])
    gib=cfg["RSS14_gib"]*ratio**cfg["p_mem"]*(n/14)**cfg["q_mem"]
    return hours,gib


def reserve(gib):
    """The original 60% allowance, rounded up to an 8 GiB boundary."""
    need(math.isfinite(gib) and gib>0,"invalid process peak")
    return 8*math.ceil(gib*1.6/8)


def predict_all(config,fits,metric,common=True,curve="sqrt",pt=None):
    for n in (14,16,18,20):
        m={row["role"]:row[curve] for row in fits if row["metric"]==metric and row["N"]==n}
        if common:
            m["current"]=m["stress"]=max(m["current"],m["stress"])
        hrs=[]
        peaks=[]
        one=[]
        for role in ROLES:
            h,u=estimate(n,m[role],config[role],pt)
            one.append(h)
            hrs.append(h*RETURNS[role])
            peaks.append(u)
        yield dict(metric=metric,N=n,curve=curve,common_JT=common,p_time=pt or "local",
                   **{role+"_M":m[role] for role in ROLES},
                   **{role+"_one_return_h":h for role,h in zip(ROLES,one)},
                   **{role+"_h":h for role,h in zip(ROLES,hrs)},
                   **{role+"_gib":u for role,u in zip(ROLES,peaks)},
                   wall_h=max(hrs),serial_h=sum(hrs),core_h=32*sum(hrs),slowest=ROLES[hrs.index(max(hrs))],
                   two_points_h=2*max(hrs),max_gib=max(peaks),sum_gib=sum(peaks),
                   max_alloc_gib=reserve(max(peaks)),
                   all_alloc_gib=sum(map(reserve,peaks)))


def output(write=False):
    config={r["role"]:r for r in anchor()}
    fits=list(forecast(list(match([*archive(),*provisional()]))))
    main,scenarios=[],[]
    for metric in ("weight","angle"):
        main.extend(predict_all(config,fits,metric))
        # Change only one assumption at a time. These are not statistical intervals.
        for opts in (dict(common=False),dict(curve="power"),dict(curve="exp"),dict(pt=2.),dict(pt=3.)):
            scenarios.extend(predict_all(config,fits,metric,**opts))
    for key,rows in (("cost_model",list(config.values())),("resources",main),("sensitivity",scenarios)):
        out=io.StringIO()
        w=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        dest=DEST/(key+".csv")
        raw=out.getvalue().encode()
        if write:
            with dest.open("xb") as f:
                f.write(raw)
        need(dest.read_bytes()==raw,"changed "+key)
        print(key,len(rows))


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    output(parser.parse_args().write)
