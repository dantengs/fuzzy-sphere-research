"""Compare the three N14 workers at one measured point. No spectrum fit."""
import csv
from pathlib import Path
import sys

import numpy as np

from ledger import INITIAL_FAILURES, ROLES, load, need
from figures import BLUE, GREEN, GREY, NAVY, ORANGE, finish, mpl, plt, settings
from resources import summarize, trace


def read_rows(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def prepare(folder, tag):
    selection, = [r for r in read_rows(folder/"measured.csv") if r["tag"]==tag and r["N"]=="14"]
    data = {j[0]["job"]:j for j in load(folder/"dmrg",exceptions=INITIAL_FAILURES)}
    jobs = [data[selection[k+"_job"]] for k in ROLES]
    sweeps = read_rows(folder/"sweeps.csv")
    times, caps, fractions = [],[],[]
    for job, role in zip(jobs, ROLES):
        j = job[0]["job"]
        rows = [a for a in sweeps if a["job"]==j]
        need([int(r["sweep"]) for r in rows]==list(range(1,int(selection["sweeps_"+role])+1))
             and all(r["role"]==role and float(r["g"])==float(selection["g"])
                     and int(r["threads"])==job[0]["ncores"] for r in rows), "wrong sweep sequence")
        cap = int(selection["M_"+role])
        ladder = [int(r["M"]) for r in rows]
        need(ladder==sorted(ladder) and ladder[-1]==cap, "wrong cap ladder")
        caps.append(f"{cap:,}" if ladder[0]==cap else f"{ladder[0]:,} → {cap:,}")
        times.append(np.array([float(r["sweep_s"]) for r in rows])/60)
        clock = "env_s" if role=="pair" else "solve_s"
        fractions.append(sum(float(r[clock]) for r in rows)/(60*sum(times[-1])))
    # Preserve the event ordering used by resources.trace, even for tied
    # timestamps. Total RSS is shown without stacking individual maxima.
    need(all(len(j[-1])==1 and j[-1][0]["stage"]=="solve" for j in jobs),"unexpected stage")
    cost = summarize(jobs)
    t,rss,_,_ = np.array(list(trace([j[-1][0] for j in jobs]))).T
    rss /= 2**20
    summary, = [r for r in read_rows(folder/"memory.csv") if r["scope"]==tag]
    need(abs(max(rss)-cost["concurrent_sample_gib"])<1e-8 and
         abs(max(rss)-float(summary["concurrent_sample_gib"]))<1e-8, "peak differs")
    return dict(g=float(selection["g"]), caps=caps, times=times, fractions=fractions, jobs=jobs,
                t=(t-t.min())/60,rss=rss,peak=max(rss),gap=cost["max_gap_s"])


def plot(a, out):
    fig,(left,right) = plt.subplots(1,2,figsize=(13.4,6.1))
    fig.subplots_adjust(left=.077,right=.96,top=.73,bottom=.254,wspace=.25)
    fig.text(.043,.912,"N = 14    同一耦合下的整扫时间与并发内存",fontsize=19,weight="bold")
    names = ("真空与 S","J","T")
    colors = (GREEN,BLUE,ORANGE)
    spec = "    ".join(f"{s}   M = {m}，{job[0]['ncores']} 核" for s,m,job in zip(names,a["caps"],a["jobs"]))
    fig.text(.043,.834,f"g = {a['g']:.9f}      {spec}",color=GREY)
    left.set_title("每个方向的实测用时",loc="left")
    right.set_title("三个进程合计的常驻内存",loc="left")
    for axis in (left,right):
        axis.grid(axis="x",visible=False)
    for label,color,marker,series in zip(names,colors,("o","s","^"),a["times"]):
        left.plot(np.arange(len(series))+1,series,color=color,marker=marker,lw=2,ms=6,label=label)
    left.set_xticks(np.arange(1,1+max(map(len,a["times"]))))
    left.set_ylim(0,1.24*max(map(max,a["times"])))
    left.set_xlabel("单向扫序号")
    left.set_ylabel("整扫用时（分钟）")
    left.legend(ncol=3,loc="upper left",fontsize=10,handlelength=1.4)
    t,rss,peak = a["t"],a["rss"],a["peak"]
    right.fill_between(t,0,rss,color="#DCECF5",step="post")
    right.step(t,rss,color=NAVY,where="post",lw=1.05)
    i = int(np.argmax(rss))
    right.scatter(t[i],peak,s=42,fc=ORANGE,ec="white",zorder=5)
    right.annotate(f"{peak:.2f} GiB",(t[i],peak),xytext=(0,10),textcoords="offset points",
                   ha="center" if .13<t[i]/max(t)<.87 else ("right" if t[i]/max(t)>=.87 else "left"),
                   color=ORANGE,weight="bold")
    right.set_ylim(0,peak*1.24)
    right.set_xlim(0,max(t))
    right.set_xlabel("距第一个进程启动（分钟）")
    right.set_ylabel("并发 RSS（GiB）")
    p,j,k = a["fractions"]
    fig.text(.044,.105,f"按整扫总时间加权，真空与 S 的环境构造占 {p:.1%}，J 和 T 的局部本征求解分别占 {j:.1%} 和 {k:.1%}。",fontsize=10.4)
    ids = "、".join(job[0]["job"] for job in a["jobs"])
    fig.text(.044,.048,f"仅计作业 {ids}。整扫不含单独测量和存盘。RSS 最大采样间隔 {a['gap']:.2f} 秒，可能漏掉短峰值。",
             color=GREY,fontsize=10)
    finish(fig,out/"timing.png","N=14 measured sweep durations and concurrent sampled RSS from three archived jobs.")


def main(folder,out,tag="measuredprior"):
    metrics = prepare(folder,tag)
    out.mkdir(parents=True,exist_ok=True)
    with mpl.rc_context(settings()):
        plot(metrics,out)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]),*sys.argv[3:])
