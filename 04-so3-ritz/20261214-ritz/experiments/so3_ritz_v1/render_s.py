"""Two scalar panels. Missing ranks have their own margin glyphs."""
import io

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, NullLocator, ScalarFormatter

INK = "#172E43"
BLUE = "#00689F"
OCHRE = "#A4431E"
GREY = "#4D606F"


def _dots(ax, data, column, marker, color, label, size, hollow=False):
    pts = [(row[0],float(row[column])) for row in data if row[column] is not None]
    x = [p[0] for p in pts]
    y = [p[1] for p in pts]
    line, = ax.plot(x, y, marker=marker, color=color, markersize=size, linestyle="none",
                    markeredgewidth=.88 if marker=="|" else 1.25, markerfacecolor="none" if hollow else color,
                    label=label, clip_on=True)
    if list(line.get_xdata()) != x or list(line.get_ydata()) != y:
        raise ArithmeticError("point identity")
    return y


def _missing(ax, data):
    missing = [r[0] for r in data if r[5] is None]
    if missing:
        ax.plot(missing, [0.035]*len(missing), transform=ax.get_xaxis_transform(),
                marker="x", color=INK, markersize=6, markeredgewidth=1.5,
                linestyle="none", label="Rank < 2")


def plot(rows):
    small = [row for row in rows if row[0] <= 17]
    style = {"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
             "font.family":"DejaVu Sans","axes.edgecolor":"#8595A1","axes.labelcolor":INK,
             "xtick.color":GREY,"ytick.color":GREY,"text.color":INK,
             "figure.facecolor":"white","pdf.fonttype":42,"mathtext.fontset":"dejavusans"}
    with mpl.rc_context(style):
        fig, axes = plt.subplots(1,2,figsize=(11,5))
        fig.subplots_adjust(left=.078, right=.975, bottom=.205, top=.73, wspace=.28)
        fig.text(.038,.919,"Scalar sector",fontweight="bold",fontsize=18)
        fig.text(.963,.928,"SO(3) RITZ   /   1.0.0",ha="right",fontsize=10,color=GREY)
        fig.text(.038,.859,"Half filling     ·     g = 1     ·     Two trial vectors     ·     Deterministic moments",
                 fontsize=10,color=GREY)
        for ax,title in zip(axes,["A     Trial separation and lower bound",
                                  "B     Separation relative to the leading term"]):
            ax.set_title(title,loc="left",fontweight="bold",color=INK,fontsize=11,pad=12)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#DCE3E8", linewidth=.8)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
            ax.tick_params(length=3)
        left,right=axes
        a = _dots(left,small,5,"o",BLUE,r"$S_2$",4.5)
        b = _dots(left,small,6,"s",OCHRE,r"$2\sigma_H$",8.3,hollow=True)
        _missing(left,small)
        left.set_xticks([2,5,8,11,14,17])
        left.set_xlim(1.35,17.65)
        left.set_ylim(-.125*max(a+b+[1.]),1.1*max(a+b+[1.]))
        left.set_xlabel("Orbital count  N")
        left.set_ylabel(r"Energy  /  $V_0$")
        left.legend(loc="center right", ncols=3, fontsize=9, frameon=False,
                    bbox_to_anchor=(.974,.872), bbox_transform=fig.transFigure,
                    borderaxespad=0, handletextpad=.25, columnspacing=1.25)
        right.set_xscale("log",base=2)
        right.axhline(1.,color=OCHRE,linestyle=(0,(4,3)),linewidth=1.1)
        ratios = _dots(right,rows,7,"|",BLUE,r"$S_2$ ratio",5.5)
        _missing(right,rows)
        right.set_xticks([2**j for j in range(1,11)])
        right.xaxis.set_major_formatter(ScalarFormatter())
        right.xaxis.set_minor_locator(NullLocator())
        right.set_xlim(1.68,1225)
        right.set_ylim(0,1.1*max(ratios+[1.]))
        right.set_xlabel("Orbital count  N  (log base 2)")
        right.set_ylabel(r"$S_2\,/\,[2\sqrt{2N}\,V_0]$")
        fig.text(.038,.035,"Crosses mark missing roots. In B, each blue tick represents one size. The dashed line marks the analytic limit.",
                 fontsize=9,color=GREY)
        raw = {}
        for ext in ("png","pdf"):
            buf = io.BytesIO()
            opts = {"CreationDate":None,"ModDate":None} if ext=="pdf" else {}
            fig.savefig(buf,format=ext,dpi=200,metadata=opts)
            raw["scalar."+ext] = buf.getvalue()
        plt.close(fig)
    return raw,dict(matplotlib=mpl.__version__, pixels=[2200,1000],
                    x_scale=["linear","log2"], first_panel_max_n=17)
