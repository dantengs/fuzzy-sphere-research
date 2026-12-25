"""Plot the two N=5..12 trajectories. Keep local model estimates off the data axes."""
import json

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
from matplotlib.ticker import FormatStrFormatter
from PIL import Image
from analyze import NS, OBS, OUT, table

def render():
    data = table(OUT/"corrected.csv")
    fits = json.loads((OUT/"audit.json").read_text(encoding="utf-8"))["fitted_examples"]
    local = next(d for d in fits if d["model"]=="log_power")
    ink, sub, blue, rust = "#142E42", "#435C6D", "#006699", "#AE4B16"
    cn = next(font for font in ("Microsoft YaHei", "Noto Sans CJK SC", "SimHei")
              if font in font_manager.get_font_names())
    with mpl.rc_context({"font.family":[cn,"DejaVu Sans"], "mathtext.fontset":"dejavusans",
                          "pdf.fonttype":42, "text.color":ink, "font.size":11,
                          "ytick.color":sub, "xtick.color":sub, "axes.labelcolor":sub,
                          "axes.spines.right":False, "axes.spines.top":False,
                          "axes.spines.left":False, "axes.edgecolor":"#BCCBD4"}):
        fig, axes = plt.subplots(1,3,figsize=(13.1,6.35))
        fig.subplots_adjust(left=.068,right=.98,top=.727,bottom=.335,wspace=.33)
        fig.text(.035,.913,"固定耦合后，三个算符的有效标度维数都随尺寸下降",
                 fontsize=19,weight="bold")
        fig.text(.036,.843,r"SO(5) 球面精确对角化    ·    以守恒流 $J$ 的能隙定标",color=sub,fontsize=11.5)
        settings = [
            (r"$\Delta_S$   单态", (2.773,3.032),[2.8,2.85,2.9,2.95,3.0],"%.2f"),
            (r"$\Delta_\phi$   矢量", (.571,.608),[.575,.58,.585,.59,.595,.60,.605],"%.3f"),
            (r"$\Delta_t$   对称无迹张量", (1.417,1.523),[1.42,1.44,1.46,1.48,1.50,1.52],"%.2f")]
        for ax,k,(title,limits,ticks,fmt) in zip(axes, OBS, settings):
            old = [float(r[k+"_matched"]) for r in data]
            fixed = [float(r[k+"_fixed"]) for r in data]
            ax.set_title(title,loc="left",pad=10,fontsize=14,color=ink)
            ax.plot(NS,old,"s--",color=rust,ms=5.6,mfc="white",mew=1.6,lw=1.9,
                    label=r"逐尺寸调 $g$，令 $\Delta_{T_{\mu\nu}}=3$")
            ax.plot(NS,fixed,"o-",color=blue,ms=6.5,mec="white",mew=.9,lw=2.2,
                    label=r"固定 $g=0.918$（插值）")
            ax.set(xlim=(4.72,12.32),xticks=NS,ylim=limits,yticks=ticks,xlabel=r"轨道数 $N$")
            ax.yaxis.set_major_formatter(FormatStrFormatter(fmt))
            ax.tick_params(axis="both",length=0,pad=6,labelsize=10)
            ax.grid(axis="y",color="#DCE7EB",linewidth=.8)
            ax.set_axisbelow(True)
            x = ax.get_position().x0
            w = ax.get_position().width
            fig.add_artist(Rectangle((x-.017,.087),w+.022,.132,transform=fig.transFigure,
                                     facecolor="#F0F5F7",ec="none",zorder=-1))
            fig.text(x,.172,r"$N=12$   原值",color=rust,fontsize=10.6)
            fig.text(x+.089,.172,f"{old[-1]:.3f}",color=rust,fontsize=12,weight="bold")
            fig.text(x+.138,.172,"固定后",color=blue,fontsize=10.6)
            fig.text(x+.19,.172,f"{fixed[-1]:.3f}",color=blue,fontsize=12,weight="bold")
            fig.text(x,.111,r"再扣除 $1/N$ 项的估计",color=ink,fontsize=10.6)
            fig.text(x+.19,.111,f"{local[k]:.3f}",color=ink,fontsize=13.5,weight="bold")
        h,l = axes[0].get_legend_handles_labels()
        fig.legend(h,l,loc="center right",bbox_to_anchor=(.99,.858),frameon=False,ncol=2,
                   handlelength=2.8,columnspacing=1.65,fontsize=11.5)
        fig.text(.052,.026,r"固定耦合取自球面 QMC 交叉点。下排估计用 $N=8$ 至 $12$ 拟合，保留对数变化，只扣除 $1/N$ 项，代表 $N=12$ 尺度的有效值。",
                 color=sub,fontsize=10.8)
        for name,dpi in [("dimensions.png",200),("dimensions.pdf",200),("preview.png",95)]:
            fig.savefig(OUT/name,dpi=dpi,facecolor="white")
        plt.close(fig)
        with Image.open(OUT/"dimensions.png") as im:
            print(im.size,im.mode,im.info.get("dpi"),cn, mpl.__version__)
            assert im.getchannel("A").getextrema()==(255,255)

if __name__=="__main__":
    render()
