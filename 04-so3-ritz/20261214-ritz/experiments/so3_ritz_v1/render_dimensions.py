"""Plot all pre-registered same-size estimates, without interpolating gaps."""
from io import BytesIO
from math import isfinite

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


def chart(rows):
    ink, grey = "#142E42", "#435F72"
    colors = ("#00649B", "#AE461D", "#136D60")
    styles = [
        [(5,"o",colors[0],r"$2s/j_2$",4.8),
         (6,"s",colors[1],r"$3s/t_1$",6.1),
         (7,"^",colors[2],r"$2s/j_1$",8.0)],
        [(8,"o",colors[0],r"$2t_1/(3j_2)$",4.8),
         (9,"^",colors[2],r"$2t_1/(3j_1)$",8.0)],
    ]
    style = {"font.family":"DejaVu Sans", "font.size":10, "text.color":ink,
             "axes.spines.top":False, "axes.spines.right":False,
             "axes.edgecolor":"#8495A1", "axes.labelcolor":ink, "pdf.fonttype":42,
             "xtick.color":grey, "ytick.color":grey, "figure.facecolor":"white"}
    counts = {}
    with mpl.rc_context(style):
        fig, axes = plt.subplots(1,2,figsize=(11.4,5.4))
        fig.subplots_adjust(left=.078, right=.973, bottom=.22, top=.65, wspace=.265)
        fig.text(.038,.917,"Singlet scalar  /  Conditional scaling dimensions",
                 fontsize=16.5, weight="bold")
        fig.text(.965,.926,"SO(3) RITZ   /   1.0.0",fontsize=10,ha="right",color=grey)
        fig.text(.038,.854,"Half filling    ·    g = 1    ·    Finite trial spaces    ·    No fit or continuum extrapolation",
                 fontsize=10, color=grey)
        for i,(ax,groups,title,unit) in enumerate(zip(axes, styles,
                 ("A     Singlet estimate by reference", "B     Agreement of the energy scales"),
                 (r"Conditional  $\widehat{\Delta}_S$", r"Scale ratio   $(t_1/3)/(j_d/2)$"))):
            ax.set_title(title,loc="left",fontweight="bold",color=ink,fontsize=11,pad=41)
            ax.set_axisbelow(True)
            ax.grid(axis="y",color="#DCE3E8",linewidth=.8)
            ax.axvline(12,linewidth=.9,color="#8495A1",linestyle=(0,(2,2)),zorder=1)
            if i:
                ax.axhline(1.,color="#AE461D",linestyle=(0,(5,3)),linewidth=1.2,zorder=1)
            top = 1.0
            missing = set()
            for col,marker,color,label,size in groups:
                xy = [(r[0],float(r[col])) for r in rows if r[col] is not None]
                missing.update(r[0] for r in rows if r[col] is None)
                if any(not isfinite(y) or y<=0 for _,y in xy):
                    raise ArithmeticError("positive finite ratio expected")
                counts[str(col)] = len(xy)
                top = max([top]+[y for _,y in xy])
                line, = ax.plot([x for x,_ in xy],[y for _,y in xy],label=label,
                          marker=marker,color=color,markerfacecolor="none" if marker!="o" else color,
                          markeredgewidth=1.2,markersize=size,linestyle="none")
                if list(zip(line.get_xdata(),line.get_ydata())) != xy:
                    raise ValueError("plot coordinate mismatch")
            if missing:
                ax.plot(sorted(missing),[.043]*len(missing),transform=ax.get_xaxis_transform(),
                        marker="x",color=ink,markersize=5,markeredgewidth=1.2,
                        linestyle="none",clip_on=False)
            ax.set_xlim(1,33)
            ax.set_ylim(-.127*top,1.13*top)
            ax.set_xticks([2,6,9,12,16,20,24,28,32])
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
            ax.set_yticks([v for v in ax.get_yticks() if 0 <= v <= 1.13*top])
            ax.tick_params(length=3)
            ax.set_xlabel("Orbital count  N",labelpad=5)
            ax.set_ylabel(unit)
            ax.legend(loc="lower left",bbox_to_anchor=(0.,1.015),borderaxespad=0,
                      frameon=False,ncols=len(groups),fontsize=10,handlelength=1.15,
                      columnspacing=1.4,handletextpad=.3)
        fig.text(.038,.060,"The dotted lines mark N = 12. Orange dashes in B indicate equal scales. Crosses mark sizes with an undefined ratio.",
                 color=grey,fontsize=9)
        files = {}
        for ext in ("png","pdf"):
            raw = BytesIO()
            fig.savefig(raw,format=ext,dpi=200,
                        metadata={"CreationDate":None,"ModDate":None} if ext=="pdf" else {})
            files["dimensions."+ext] = raw.getvalue()
        plt.close(fig)
    return files, dict(matplotlib=mpl.__version__, pixels=[2280,1080], counts=counts)
