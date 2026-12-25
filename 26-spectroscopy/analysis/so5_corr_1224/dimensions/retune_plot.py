"""Illustrate the inverse calibration and non-unique large-size predictions."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from retune import N, D, GRID, OUT, residual, weights, table


def render():
    cn = next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","SimHei")
              if f in font_manager.get_font_names())
    ink, sub, blue, orange, green = "#122E40","#40586A","#00659A","#AA450D","#00715B"
    with mpl.rc_context({"font.family":[cn,"DejaVu Sans"],"pdf.fonttype":42,
                         "font.size":11,"text.color":ink,"axes.labelcolor":ink,
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.spines.left":False,"axes.edgecolor":"#B5C4CD",
                         "xtick.color":sub,"ytick.color":sub}):
        fig,(a,b) = plt.subplots(1,2,figsize=(12.7,5.18))
        fig.subplots_adjust(left=.078,bottom=.24,top=.754,right=.978,wspace=.275)
        fig.text(.029,.901,"修正后能否重新定标？有限尺寸趋势能否外推？",fontsize=18,weight="bold")
        for ax in [a,b]:
            ax.tick_params(length=0,pad=6,labelsize=10)
            ax.set_axisbelow(True)
            ax.grid(axis="y",color="#DAE4EB",linewidth=.85)
        a.set_title(r"应力张量偏离 3 的幅度",loc="left",pad=12,fontsize=13.5)
        a.axhline(0,color=ink,lw=1.05)
        x=np.linspace(.5,2.,600)
        for n,color,m,ls in [(11,orange,"s","--"),(12,blue,"o","-")]:
            f=residual(n,*weights())
            a.plot(x,1000*f(x),color=color,lw=2,ls=ls,label=f"$N={n}$")
            a.plot(GRID,1000*f(GRID),linestyle="none",marker=m,ms=4.5,mec=color,
                   mfc="white",mew=1.25)
            a.scatter(f.roots(),np.zeros(len(f.roots())),color=ink,s=32,zorder=6)
        a.set(xlim=(.47,2.03),ylim=(-11.5,32),xticks=[.5,.75,1.,1.25,1.5,1.75,2],
              yticks=[-10,0,10,20,30],xlabel=r"扫描耦合 $g$",ylabel=r"$10^3\,(\widetilde{\Delta}_T-3)$")
        a.legend(frameon=False,loc="upper center",ncol=2,fontsize=10)
        a.annotate(r"最低值 $3.00137$",xy=(.8822,1.374),xytext=(.805,12.7),
                   arrowprops=dict(arrowstyle="->",color=blue),color=blue,fontsize=10)
        a.text(1.28,-6.4,"两个黑点为 11 轨道的解",fontsize=10,color=sub)
        b.set_title(r"固定 $g=0.918$ 的单态维数",loc="left",pad=12,fontsize=13.5)
        fits={r["model"]:r for r in table(D/"models.csv") if r["operator"]=="S"}
        b.axvspan(12,65,color="#EEF3F7",zorder=-1)
        b.axvline(12,color="#99AEBF",lw=.9)
        b.set_xscale("log",base=2)
        x=np.geomspace(8,64,500)
        for model,func,color,ls,label in [
            ("corrected_log",np.log(x/12),blue,"-",r"$A+B\log(N/12)$"),
            ("corrected_half",(12/x)**.5,orange,"--",r"$A+B\sqrt{12/N}$"),
            ("corrected_one",12/x,green,"-.",r"$A+B(12/N)$")]:
            r=fits[model]
            b.plot(x,float(r["A"])+float(r["B"])*func,color=color,ls=ls,lw=2,label=label)
        b.scatter(N,[float(r["S"]) for r in table(OUT/"local_power_subtracted.csv")],
                  c=ink,edgecolors="white",s=36,zorder=6)
        b.set(xlim=(7.65,65),ylim=(2.563,2.701),ylabel=r"$\widetilde{\Delta}_s$",
              xlabel=r"轨道数 $N$（对数坐标）",yticks=[2.58,2.60,2.62,2.64,2.66,2.68,2.70])
        ticks=[8,10,12,16,24,32,48,64]
        b.set_xticks(ticks,labels=ticks)
        b.text(13,2.686,"外推区域",color=sub,fontsize=10.4)
        b.legend(loc="lower left",frameon=True,facecolor="white",edgecolor="none",
                 framealpha=.95,fontsize=9.6)
        fig.text(.042,.059,r"左图在每个 $g$ 重新估计 $1/N$ 修正，空心点来自已算的耦合。右图只用 $N=8$ 至 $12$ 的修正值拟合，阴影区没有加入更多能谱数据。",
                 color=sub,fontsize=10.3)
        for name,dpi in [("comparison.png",200),("comparison.pdf",200),("preview.png",95)]:
            fig.savefig(D/name,dpi=dpi,facecolor="white")
        plt.close(fig)


if __name__=="__main__":
    render()
