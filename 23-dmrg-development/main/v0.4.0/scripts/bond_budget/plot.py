"""Render only already audited conditional projections."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from cost_projection import DEST,output,table
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"calibration"))
from figures import BLUE,GREEN,GREY,NAVY,ORANGE,finish,mpl,plt,settings
from matplotlib.ticker import NullLocator
import numpy as np


def make(path):
    output()
    rows=[r for r in table(DEST/"resources.csv") if r["metric"]=="weight"]
    x=np.array([int(r["N"]) for r in rows])
    def get(name):
        return np.array([float(r[name]) for r in rows])
    low,high=[np.array([float(r["wall_h"]) for r in table(DEST/"sensitivity.csv")
                       if r["metric"]=="weight" and r["curve"]==m]) for m in ("power","exp")]
    fig,axes=plt.subplots(1,3,figsize=(14.8,6.45))
    fig.subplots_adjust(left=.056,right=.978,top=.72,bottom=.24,wspace=.29)
    fig.text(.038,.904,"按相近丢弃权重估算单点资源",size=21,weight="bold")
    fig.text(.038,.827,"按 N = 12 升档的丢弃权重估算键维   /   每路 32 个物理核   /   真空与 S、J、T 分别做 5、3、4 个往返",
             size=12,color=GREY)
    for ax,heading in zip(axes,("A    名义键维（千）","B    并行等待（小时）","C    进程峰值（GiB）")):
        ax.set_yscale("log")
        ax.set_xticks(x)
        ax.set_xlabel("轨道数 N",labelpad=6)
        ax.set_xlim(13.55,20.8)
        ax.set_title(heading,loc="left")
        ax.yaxis.set_minor_locator(NullLocator())
        ax.grid(axis="x",visible=False)
    def ticks(ax,vals):
        ax.set_yticks(vals,labels=[f"{z:,}" for z in vals])
    def line(ax,y,c,label,marker,dy):
        ax.plot(x,y,lw=2.1,marker=marker,markersize=6.5,color=c,markerfacecolor="white",
                markeredgewidth=1.7,label=label,zorder=4)
        for xx,yy in zip(x,y):
            text=f"{yy:,.0f}" if yy>=100 else f"{yy:.1f}"
            offset=-24 if ax is axes[2] and c==BLUE and xx==18 else dy
            ax.annotate(text,(xx,yy),xytext=(0,offset),textcoords="offset points",color=c,ha="center",
                        va="center",fontsize=10,weight="bold")
    a,b,c=axes
    a.set_ylim(4.2,400)
    ticks(a,[5,10,20,50,100,200])
    line(a,get("current_M")/1000,BLUE,"J 与 T","o",13)
    line(a,get("pair_M")/1000,GREEN,"真空与 S","s",-13)
    b.set_ylim(4,5500)
    ticks(b,[5,10,50,100,500,1000])
    line(b,get("wall_h"),ORANGE,"三路并行","o",21)
    b.fill_between(x,low,high,alpha=.17,color=ORANGE,label="键维模型变化")
    c.set_ylim(80,85000)
    ticks(c,[100,500,2000,10000,40000])
    line(c,get("sum_gib"),NAVY,"三路相加","s",14)
    line(c,get("max_gib"),BLUE,"最大单路","o",-14)
    c.axhline(1511,color=GREY,ls="--",lw=1.2)
    c.text(19.75,950,"单节点约 1,511",ha="center",color=GREY,size=9)
    for ax in axes:
        ax.legend(loc="upper left",ncol=1,fontsize=9.7,frameon=False,labelspacing=.44,
                  borderaxespad=.1,handlelength=1.8)
    fig.text(.038,.092,"纵轴均为对数刻度。阴影只改变键维的增长式，未覆盖扫数、硬件及大矩阵运算成本的变化。",color=GREY,size=10.7)
    fig.text(.038,.044,"本模型从 N = 18 起预测单路超过 1,511 GiB。时间假定内存充足，未计排队、预扫和第二个实算点。",color=GREY,size=10.7)
    finish(fig,path,"Projected DMRG cost per coupling using fixed channel-specific discarded weight")


if __name__=="__main__":
    with mpl.rc_context(settings()):
        make(DEST/"cost.png")
