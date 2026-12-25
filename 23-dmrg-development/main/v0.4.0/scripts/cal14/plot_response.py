"""Small-size response curves, prediction errors, and the independent calibration checks."""
import csv
import json
from pathlib import Path
import sys

from scalar import digest, need
from figures import BLUE, GREEN, GREY, NAVY, ORANGE, finish, mpl, plt, settings
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter, LogLocator, MaxNLocator
import numpy as np


def table(path,number):
    with path.open(encoding="utf-8",newline="") as f:
        return [dict(r,**{k:float(r[k]) for k in number}) for r in csv.DictReader(f)]


def spectra(levels,tests,out):
    fig,axes = plt.subplots(1,3,figsize=(14,5.55))
    fig.subplots_adjust(left=.07,right=.98,bottom=.27,top=.72,wspace=.3)
    fig.text(.035,.923,"小尺寸实算谱中的标量维数",fontsize=19,weight="bold")
    fig.text(.035,.837,"同一尺寸内按 g 排列。各图纵轴范围不同，斜率取定标点附近宽度 0.001 的两个实算端点。",color=GREY)
    for k,(ax,n) in enumerate(zip(axes,("6","8","10"))):
        data = [r for r in levels if r["N"]==n and r["source"]=="ED"]
        narrow, = [r for r in tests if r["N"]==n and r["source"]=="ED" and r["band"]=="narrow"]
        x,y = np.asarray([(r["g"],r["Delta_S"]) for r in data]).T
        need(all(np.diff(x)>0) and x[0]<narrow["check_g"]<x[-1],"unexpected ED abscissae")
        ax.set_title(f'N = {n}     斜率 {narrow["slope_g"]:.5f}',loc="left",fontsize=13)
        ax.plot(x,y,color=BLUE,alpha=.52,lw=1.35,zorder=1)
        ax.scatter(x,y,s=32,c=BLUE,linewidths=.65,edgecolors="white",zorder=2)
        ax.axvline(narrow["check_g"],color=GREY,ls=":",lw=1,zorder=0)
        ax.scatter(narrow["check_g"],narrow["check_S"],color=ORANGE,s=84,marker="D",
                   edgecolors="white",linewidths=1.1,zorder=3)
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5,steps=[1,2,5,10]))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.margins(.085,.13)
        ax.set_xlabel("耦合  g = V/U")
        if k==0:
            ax.set_ylabel(r"$\Delta_S$")
    fig.legend(handles=[Line2D([],[],marker="o",color=BLUE,ls="",label="ED 实算"),
                        Line2D([],[],marker="D",color=ORANGE,ls="",label="留出的 ED 定标点")],
               loc="lower center",bbox_to_anchor=(.5,.081),ncol=2)
    fig.text(.035,.036,"实线只连接相邻实算点。定标点附近有多个 g 值相近的点，图中会重合。精确数值见 levels.csv。",
             fontsize=10,color=GREY)
    finish(fig,out/"response.png","ED levels including all measured g in the wide and narrow intervals.")


def errors(tests,out):
    fig,axes = plt.subplots(1,2,figsize=(13,6.15),gridspec_kw={"width_ratios":[1.2,1]})
    fig.subplots_adjust(left=.095,right=.97,bottom=.26,top=.71,wspace=.32)
    fig.text(.038,.925,"两端实算能否预测匹配点的标量维数",fontsize=19,weight="bold")
    fig.text(.038,.847,"预测只使用两端。误差取预测与留出点实算值之差的绝对值，越低越好。纵轴为对数刻度。",color=GREY)
    a,b = axes
    for ax in axes:
        ax.set_yscale("log")
        ax.tick_params(which="minor",length=0)
        ax.grid(axis="x",visible=False)
    a.set_title("A   ED 端点，改变扫描区间宽度",loc="left",fontsize=13)
    x = np.arange(4)
    for n,marker,offset in zip(("6","8","10"),("o","s","^"),(-.055,0.,.055)):
        rows = {r["band"]:r for r in tests if r["source"]=="ED" and r["N"]==n}
        for method,color,ls in [("R_linear",BLUE,"-"),("R_cubic",GREEN,"--")]:
            ys = [abs(rows[k]["err_"+method]) if k in rows else np.nan
                  for k in ("narrow","w010","w020","w040")]
            a.plot(x+offset,ys,lw=1.25,ls=ls,color=color,marker=marker,ms=6,markeredgewidth=.6,
                   markeredgecolor="white")
    a.set_xticks(x,["0.001","0.010","0.020","0.040"])
    a.set_xlabel("两端的耦合差  Δg")
    a.set_ylabel(r"$|\Delta_S^{\rm pred}-\Delta_S^{\rm check}|$")
    a.set_ylim(1e-13,3e-4)
    a.yaxis.set_major_locator(LogLocator(numticks=9))
    a.margins(x=.09)
    cold, = [r for r in tests if r["source"]=="cold" and r["N"]=="10"]
    exact, = [r for r in tests if r["source"]=="ED" and r["N"]=="10" and r["band"]=="narrow"]
    b.set_title("B   N = 10 的 DMRG 误差来源",loc="left",fontsize=13)
    vals = [abs(cold["err_R_linear"]),abs(cold["err_R_cubic"]),abs(cold["check_S"]-exact["check_S"])]
    b.bar(range(3),vals,color=[BLUE,GREEN,ORANGE],width=.52)
    for i,y in enumerate(vals):
        b.text(i,1.34*y,f"{y:.2e}",ha="center",fontsize=10)
    b.set_xticks(range(3),["线性预测\n与实算","Hermite 预测\n与实算","各自实算\nDMRG 与 ED"])
    b.set_ylim(1e-8,1e-3)
    b.set_xlabel("两种插值均使用间距为 0.001 的端点")
    fig.legend(handles=[Line2D([],[],color=BLUE,label="对 R 线性插值"),
                        Line2D([],[],color=GREEN,ls="--",label="对 R 作 Hermite 插值")]+
                       [Line2D([],[],marker=m,color=GREY,ls="",label="N = "+n)
                        for m,n in zip(("o","s","^"),("6","8","10"))],
               loc="lower center",bbox_to_anchor=(.5,.071),ncol=5)
    fig.text(.038,.031,"R = ΔT − 3。A 中横轴按类别等距，符号略微错开。N = 10 缺 0.040 的上端点。极小误差受求根精度影响。",
             fontsize=10,color=GREY)
    finish(fig,out/"holdout.png","Held-out absolute errors versus interval width, and N10 cold DMRG against ED.")


def main(root,out):
    files = (root/"levels.csv",root/"holdout.csv")
    levels = table(files[0],["g","Delta_S"])
    trials = table(files[1],["slope_g","check_g","check_S","err_R_linear","err_R_cubic"])
    if out.exists():
        old = json.loads((out/"figures.json").read_text())
        need(old["inputs"]=={p.name:digest(p) for p in files},"use a new plot directory")
    else:
        out.mkdir(parents=True)
    with mpl.rc_context(settings()):
        spectra(levels,trials,out)
        errors(trials,out)
        config = dict(inputs={p.name:digest(p) for p in files},dpi=165,matplotlib=mpl.__version__,
                      numpy=np.__version__,fonts=mpl.rcParams["font.family"],method="Held-out measured values",
                      outputs=["response.png","holdout.png"])
        (out/"figures.json").write_text(json.dumps(config,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main(*(Path(p) for p in sys.argv[1:]))
