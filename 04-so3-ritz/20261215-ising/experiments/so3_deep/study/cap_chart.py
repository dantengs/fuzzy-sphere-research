"""Plot all finite-shell estimates without a fitted curve or statistical error bars."""
from io import BytesIO
import math
from pathlib import Path
import warnings
from artifacts import pretty


def figure(rows):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib import font_manager as fm
    from matplotlib.ticker import MaxNLocator

    regular = fm.FontProperties(fname=r"C:\Windows\Fonts\msyh.ttc")
    bold = fm.FontProperties(fname=r"C:\Windows\Fonts\msyhbd.ttc")
    ink, muted = "#142F40", "#435D71"
    blue, amber, green = "#005E9F", "#B84E13", "#007863"
    light, red = "#8295A2", "#9A3E69"
    record, files = [], {}
    style = {"font.family":"DejaVu Sans","font.size":10,"text.color":ink,
             "axes.spines.top":False,"axes.spines.right":False,
             "axes.spines.left":False,"axes.edgecolor":"#A4B3BD","axes.labelcolor":ink,
             "xtick.color":muted,"ytick.color":muted,"pdf.fonttype":42,"figure.facecolor":"white"}
    if not all(Path(prop.get_file()).is_file() for prop in (regular,bold)):
        raise RuntimeError("CJK typeface unavailable")

    def text(x,y,s,sz=10,face=regular,**kw):
        return fig.text(x,y,s,fontsize=sz,fontproperties=face,**kw)

    def number(v):
        if v is None or v=="":
            return None
        if not math.isfinite(float(v)):
            raise ArithmeticError("nonfinite coordinate")
        return float(v)

    def caption(key):
        v=number(rows[-1][key])
        return "缺失" if v is None else f"{v:.4f}"

    def panel(ax,letter,title,ylabel,yunit,series,baseline=None):
        ax.set_title(letter+"    "+title,loc="left",fontproperties=bold,fontsize=12,pad=32)
        ax.set_ylabel(ylabel,fontsize=11,labelpad=9)
        ax.set_xlabel("N",fontsize=10,labelpad=4)
        ax.grid(axis="y",linewidth=.65,color="#DFE6EA")
        ax.tick_params(axis="y",length=0,pad=7)
        ax.tick_params(axis="x",length=3,pad=5)
        ax.set_xlim(2.5,12.5)
        ax.set_xticks(range(3,13))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5,min_n_ticks=3))
        ax.set_axisbelow(True)
        if baseline is not None:
            ax.axhline(baseline,color="#6C8494",lw=.85,dashes=(4,3),zorder=1)
        recorded=[]
        for label,key,mark,c,fill,which in series:
            points=[]
            for r in rows:
                x,y=int(r["N"]),number(r[key])
                if which=="valid" and r["verified_low_modes"]!="True":
                    continue
                if which=="flagged" and r["verified_low_modes"]!="False":
                    continue
                points.append([x,y])
            recorded.append(dict(field=key,series=label,scope=which,coordinates=points))
            shown=[(x,y) for x,y in points if y is not None]
            if shown:
                xx,yy=zip(*shown)
                ax.plot(xx,yy,color=c,lw=0,ls="None",marker=mark,ms=6.4 if fill else 7.8,
                        mec=c,mew=1.4,mfc=c if fill else "none",label=label)
        ax.margins(y=.13)
        handles,labels=ax.get_legend_handles_labels()
        ax.legend(handles,labels,loc="lower left",bbox_to_anchor=(-.02,1.013),
                  borderaxespad=0,frameon=False,ncol=4,columnspacing=1.15,
                  handletextpad=.45,handlelength=1.1,prop=fm.FontProperties(fname=regular.get_file(),size=9.2))
        record.append(dict(panel=letter,title=title,unit=yunit,baseline=baseline,series=recorded))

    def estimates(variable,color):
        return [("第 2 层","d2_"+variable,"o",light,False,"all"),
                ("第 8 层","d8_"+variable,"o",color,True,"all"),
                ("显式核验通过","explicit_"+variable,"D",green,False,"valid"),
                ("显式核验未通过","explicit_"+variable,"x",red,True,"flagged")]

    with warnings.catch_warnings(),matplotlib.rc_context(style):
        warnings.filterwarnings("error",message="Glyph .*")
        fig,axes=plt.subplots(2,2,figsize=(12.7,9.1))
        fig.subplots_adjust(left=.083,right=.975,bottom=.134,top=.776,wspace=.24,hspace=.68)
        text(.041,.94,"S 算符的有限尺寸标度维数",18,bold)
        text(.963,.948,"SO(3)    /    2.1.0",10,color=muted,ha="right")
        text(.041,.897,"半填充    g = V0 = 1      ·      每味 N 个轨道      ·      每层共用同一真空      ·      主重叠阈值 1e−8",10.4,color=muted)
        text(.963,.897,"N = 12    J  "+caption("d8_DeltaS_J")+"       T  "+caption("d8_DeltaS_T"),
             10.4,bold,ha="right")
        panel(axes[0,0],"A","用守恒流候选态 J 定标",r"$2s/j$","DeltaS_J",estimates("DeltaS_J",blue))
        panel(axes[0,1],"B","用应力张量候选态 T 定标",r"$3s/t$","DeltaS_T",estimates("DeltaS_T",amber))
        panel(axes[1,0],"C","两种能量单位之比",r"$2t/(3j)$","ratio",estimates("ratio",blue),1.)
        panel(axes[1,1],"D","第 8 层的完整能量残差与能隙之比",r"$r/\mathrm{gap}$","relative_width",
              [("真空","r0_over_s","v",muted,False,"all"),("S","rS_over_s","s",red,True,"all"),
               ("J","rJ_over_j","o",blue,False,"all"),("T","rT_over_t","^",amber,True,"all")])
        text(.041,.058,"实心圆是受限试探空间的第 8 层估计。显式核验独立使用完整中性基底，叉号保留未通过的结果。虚线表示两套标尺相同。",9.5,color=muted)
        text(.041,.031,"s、j、t 为三条能隙。真空和 S 的残差均除以 s。负的残差平方无法开方，图中留空，原值和所有标记见随附表。无统计误差条或外推。",9.4,color=muted)
        for fmt in ("png","pdf"):
            buf=BytesIO()
            meta={"Creator":"SO(3) 2.1.0","CreationDate":None,"ModDate":None} if fmt=="pdf" else {}
            fig.savefig(buf,format=fmt,dpi=188,metadata=meta)
            files["DeltaS."+fmt]=buf.getvalue()
        plt.close(fig)
    files["DeltaS-points.json"]=pretty(record)
    return files
