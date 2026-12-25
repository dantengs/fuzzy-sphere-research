"""Report figures from finished records. No changes to solutions or scientific inputs.

python -B scripts/calibration/figures.py results_cluster/calibration_n10
"""
import argparse
from contextlib import nullcontext
import hashlib
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, FormatStrFormatter
import numpy as np
from scipy.interpolate import CubicHermiteSpline

from resources import load, trace, summarize, write_csv

NAVY, BLUE, ORANGE, GREEN, GREY = "#17314B","#006497","#B14009","#007660","#52687A"


def settings():
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    zh = next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","Noto Sans SC","SimHei") if f in fonts)
    return {"font.family":["DejaVu Sans",zh], "font.size":11, "axes.titlesize":14,
            "axes.titleweight":"bold", "axes.titlepad":12, "axes.labelsize":11,
            "axes.spines.top":False, "axes.spines.right":False,"axes.edgecolor":"#B7C6D1",
            "axes.labelcolor":NAVY, "axes.titlecolor":NAVY, "text.color":NAVY,
            "axes.grid":True,"grid.color":"#E3EAF0","grid.linewidth":.8, "axes.axisbelow":True,
            "xtick.labelsize":10,"ytick.labelsize":10, "xtick.color":GREY,"ytick.color":GREY,
            "xtick.direction":"out","ytick.direction":"out","legend.frameon":False,
            "axes.formatter.useoffset":False,"figure.facecolor":"white","legend.fontsize":10,
            "savefig.bbox":None,"path.simplify":False,"axes.unicode_minus":True}


def read(p):
    return json.loads(p.read_text(encoding="utf-8"))


def finish(fig, path, description):
    fig.savefig(path, dpi=165, facecolor="white",metadata={"Description":description})
    plt.close(fig)


def spectra(n, raw, out):
    p = read(raw/"proposal.json")
    c = read(raw/"confirmation.json")["final"]
    measured = p["final"]["rows"]
    lo,hi = (s["g"] for s in measured)
    width = hi-lo
    fit = CubicHermiteSpline([lo,hi],[r["F"] for r in measured],[r["dF"] for r in measured],
                             extrapolate=False)
    if n == 10:
        comp = read(raw/"comparison.json")
        star = comp["ED_star"]["g"]
        ed = comp["ED_points"]
    else:
        ref = read(raw/"reference-check.json")
        star = ref["root_ED"]
        e = ref["E_ED"]
        ed = [dict(g=ref["root_DM"], F=(e["vacuum"]-e["current"])+2*(e["stress"]-e["current"]),
                   Delta_S=ref["delta_S_ED_same_g"])]
    assert abs(float(fit(p["root"]))) < 1e-12
    x = np.linspace(lo,hi,301)
    fig,axes = plt.subplots(1,2,figsize=(12.15,5.85))
    fig.subplots_adjust(left=.085,bottom=.215,top=.715,right=.975,wspace=.26)
    fig.text(.052,.92, f"N = {n}   有限尺寸耦合定标",fontsize=19,weight="bold")
    fig.text(.052,.855, f"DMRG 插值  {p['root']:.10f}     /     ED 定标  {star:.10f}     /     独立复算  "
             + f"ΔS = {c['Delta_S']:.9f}",color=GREY,fontsize=12)
    ax,ay = axes
    scale = 4 if n==10 else 3
    ax.set_title("A    应力张量匹配条件", loc="left")
    ay.set_title("B    标量 S 的独立预测", loc="left")
    ax.set_ylabel(r"$10^{" + str(scale) + r"} F(g)$")
    ay.set_ylabel(r"$\Delta_S$")
    ax.axhline(0,color=GREY,lw=1.2)
    ax.plot(x,fit(x)*10**scale,color=BLUE,lw=1.8,zorder=2,ls="--")
    ax.axvline(p["root"],color=BLUE,lw=.9,ls=":",zorder=1)
    ax.axvline(star,color=ORANGE,lw=.9,ls="-.",zorder=1)
    ax.scatter([p["root"]],[0],s=128,marker="D",facecolor="none",edgecolor=BLUE,zorder=3,lw=1.6)
    for a,key in zip(axes,("F","Delta_S")):
        m = 10**scale if key=="F" else 1.
        a.set_xlabel("耦合  g = V/U")
        a.scatter([r["g"] for r in measured],[m*r[key] for r in measured],
                  s=70,color=BLUE,marker="o",zorder=5)
        a.scatter([c["g"]],[m*c[key]],marker="s",s=57,color=GREEN,zorder=6)
        a.scatter([r["g"] for r in ed],[m*r[key] for r in ed],
                  s=99,color=ORANGE,marker="x",lw=2,zorder=7)
        a.set_xlim(lo-.075*width,hi+.075*width)
        a.set_xticks(np.linspace(lo,hi,5))
        a.xaxis.set_major_formatter(FormatStrFormatter("%.5f" if n==10 else "%.4f"))
        a.yaxis.set_major_locator(MaxNLocator(nbins=6))
        a.margins(y=.12)
    ay.yaxis.set_major_formatter(FormatStrFormatter("%.5f"))
    legend = [Line2D([],[],marker="o",color=BLUE,ls="none",label="DMRG 端点"),
              Line2D([],[],ls="--",lw=1.6,color=BLUE,label="三次 Hermite 插值"),
              Line2D([],[],ls="none",marker="D",markerfacecolor="none",color=BLUE,label="插值零点"),
              Line2D([],[],marker="s",color=GREEN,ls="none",label="新初态复算"),
              Line2D([],[],marker="x",color=ORANGE,ls="none",mew=2,ms=8,label="ED 实算")]
    fig.legend(handles=legend,loc="lower center",ncol=5,bbox_to_anchor=(.5,.064))
    note = "N = 6 的复算点、插值零点和 ED 点在图中重合。" if n==6 else "竖线分别标出 DMRG 和 ED 的零点。"
    fig.text(.065,.031, r"$F=2E_T-3E_J+E_0,\quad\Delta_S=2(E_S-E_0)/(E_J-E_0)$",fontsize=10,color=GREY)
    fig.text(.965,.031, note+"图中为单次结果，未画统计误差条。",ha="right",fontsize=9.4,color=GREY)
    finish(fig, out/"calibration.png",f"N={n}, DMRG Hermite estimate {p['root']:.12g}, "
           f"ED estimate {star:.12g}, independently recomputed scalar dimension {c['Delta_S']:.12g}.")
    table = [dict(source="DMRG",g=r["g"],F=r["F"],Delta_S=r["Delta_S"]) for r in (*measured,c)]
    table += [dict(source="ED",g=r["g"],F=r["F"],Delta_S=r["Delta_S"]) for r in ed]
    write_csv(out/"points.csv",table)


def timing(n, raw, out):
    jobs = load(raw)
    groups = {"lo":"左端","hi":"右端","confirm":"独立复算","wider":"加宽复核"}
    roles = {"pair":"真空 / S","current":"J","stress":"T"}
    names = [f"{'g10' if n==10 else 'gs6'}-{p}-{r}" for p in groups for r in roles]
    jobs = sorted([j for j in jobs if j[0]["name"] in names],key=lambda x:names.index(x[0]["name"]))
    cost = summarize(jobs)
    first = min(j[2] for j in jobs)
    unit = 60 if n==10 else 1
    st = [s for j in jobs for s in j[-1]]
    samples = np.asarray(list(trace(st)))
    t,rss = (samples[:,0]-first)/unit, samples[:,1]/2**20
    peak = cost["concurrent_sample_gib"]
    fig,(ax,ay) = plt.subplots(2,1,sharex=True,figsize=(11.65,7.9),gridspec_kw={"height_ratios":[1.5,1]})
    fig.subplots_adjust(left=.198,right=.963,top=.803,bottom=.142,hspace=.2)
    fig.text(.045,.936,f"N = {n}    DMRG 并行作业与内存",fontsize=19,weight="bold")
    fig.text(.045,.88,f"求解及核验作业的运行时间并集  {cost['slurm_active_union_s']:.0f} 秒"
             + f"       单进程峰值  {cost['max_process_gib']:.3f} GiB       并发采样峰值  {peak:.3f} GiB",
             fontsize=11.6,color=GREY)
    ticks = []
    for k,(rec,_,start,end,stages) in enumerate(jobs):
        _,pt,role = rec["name"].split("-")
        ticks.append(f"{groups[pt]}   {roles[role]}   {rec['job']}")
        for stage in stages:
            mode = stage["stage"]
            color,pattern = { "solve":(BLUE,None), "verify":(ORANGE,"////") }.get(mode,(GREEN,".."))
            ax.barh(k,stage["elapsed"]/unit,left=(stage["start"]-first)/unit,height=.67,
                    color=color,edgecolor="white",hatch=pattern,lw=.25)
    ax.set_yticks(range(len(jobs)),ticks)
    ax.invert_yaxis()
    ax.grid(False,axis="y")
    ax.tick_params(axis="y",length=0,pad=7)
    ax.legend(handles=[Patch(facecolor=BLUE,label="求解与写入"),
        Patch(facecolor=ORANGE,edgecolor="white",hatch="////",label="独立核验"),
        Patch(facecolor=GREEN,edgecolor="white",hatch="..",label="读档测量")],
        ncol=3,loc="lower left",bbox_to_anchor=(0,.982))
    ay.fill_between(t,rss,step="post",color=BLUE,alpha=.14)
    ay.step(t,rss,where="post",lw=1.15,color=BLUE)
    idx = np.argmax(rss)
    ay.plot(t[idx],peak,"o",color=ORANGE,ms=5)
    ay.set_ylabel("进程 RSS 合计（GiB）")
    ay.set_xlabel("自首个作业开始的时间（"+("分钟" if unit>1 else "秒")+"）")
    ay.set_xlim(0,max(t)*1.008)
    ay.set_ylim(0,peak*1.14)
    ay.yaxis.set_major_locator(MaxNLocator(nbins=5))
    fig.text(.5,.043,"图中只计各耦合点的 DMRG 作业。下图按约 1 秒间隔采样，同一时刻相加。"
             "空档包含调度及分析，未计入时长并集。",ha="center",fontsize=9.5,color=GREY)
    finish(fig,out/"resources.png",f"N={n} concurrent DMRG workers. Largest observed RSS total {peak:.3f} GiB.")
    return cost


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--out",type=Path)
    a=parser.parse_args()
    n = 6 if a.folder.name.endswith("_n6") else 10
    raw = a.folder/("raw" if n==6 else "dmrg")
    out = a.out or a.folder/"figures"
    out.mkdir(exist_ok=False,parents=True)
    presets = Path.home()/".codex/skills/scientific-visualization/scripts"
    if (presets/"style_presets.py").is_file():
        sys.path.insert(0,str(presets))
        from style_presets import style_context
        base = style_context("default",palette_name="okabe_ito_on_white")
    else:
        base = nullcontext()
    with base, mpl.rc_context(settings()):
        spectra(n,raw,out)
        cost=timing(n,raw,out)
        meta = dict(n=n,source=raw.name,receipt=hashlib.sha256((raw/"receipts.sha256").read_bytes()).hexdigest(),
                    images=["calibration.png","resources.png"],dpi=165,fonts=mpl.rcParams["font.family"],
                    matplotlib=mpl.__version__,numpy=np.__version__,scope="Internal research report",
                    fit="Cubic Hermite, only between measured endpoints, F = 2 E_T - 3 E_J + E0",
                    memory="RSS samples held until next sample or exit, solver jobs only",worker_summary=cost)
    (out/"figures.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__ == "__main__":
    main()
