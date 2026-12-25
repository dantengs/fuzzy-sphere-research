"""Three checks of the proposed shared scalar perturbation."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from shared import D, table


def render():
    checks=table(D/"checks.csv")
    towers=table(D/"towers.csv")[-5:]
    def col(field, rows=checks):
        return np.array([float(r[field]) for r in rows])
    n=col("N")
    assert np.array_equal(n,col("N",towers))
    cn=next(f for f in ("Microsoft YaHei","Noto Sans CJK SC","SimHei")
            if f in font_manager.get_font_names())
    ink,sub,blue,orange,green="#142E42","#435C6D","#006899","#AE4B16","#00705C"
    with mpl.rc_context({"font.family":[cn,"DejaVu Sans"],"pdf.fonttype":42,
                         "font.size":11,"text.color":ink,"axes.labelcolor":ink,
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.spines.left":False,"axes.edgecolor":"#B5C4CD",
                         "xtick.color":sub,"ytick.color":sub}):
        fig,(a,b,c)=plt.subplots(1,3,figsize=(13.6,5.35))
        fig.subplots_adjust(left=.062,right=.98,bottom=.252,top=.715,wspace=.324)
        fig.text(.024,.91,"同一个运行耦合能描述三个标量的变化，但未通过后裔检验",
                 fontsize=18.4,weight="bold")
        fig.text(.025,.832,r"SO(5) 球面精确对角化    ·    $N=8$ 至 $12$    ·    左、中图比较 $g=0.9$ 到 $1.0$ 的变化，右图使用原定标点的矩阵元",
                 color=sub,fontsize=11.1)
        for ax in (a,b,c):
            ax.tick_params(length=0,pad=6,labelsize=10)
            ax.grid(axis="y",color="#DBE3E8",lw=.8)
            ax.set_axisbelow(True)
        a.set_title(r"三个标量给出的 $\delta\lambda_s$",loc="left",pad=11,fontsize=13)
        a.plot(n,col("delta_lambda"),"--",color=ink,lw=1.7,label="联合拟合")
        for k,label,m,color,size in [("dl_s","$s$","s",orange,6),
                                      ("dl_phi",r"$\phi$","o",blue,8),("dl_t","$t$","^",green,4.8)]:
            a.plot(n,col(k),marker=m,mfc="white" if k=="dl_phi" else color,mew=1.3,
                   ms=size,color=color,ls="none",label=label)
        a.set(xticks=n,xlim=(7.8,12.23),ylim=(.044,.059),yticks=[.045,.048,.051,.054,.057],
              xlabel=r"轨道数 $N$")
        a.legend(loc="upper left",ncol=4,frameon=False,fontsize=9.6,handletextpad=.35,
                 columnspacing=.65,handlelength=1.65)
        b.set_title(r"$N=12$ 的能隙比变化",loc="left",pad=11,fontsize=13)
        b.axhline(0,color=ink,lw=1)
        ticks=np.arange(3)
        for i,key,label,color in [(-1,"pred","拟合预测",orange),(1,"data","已有能谱",blue)]:
            vals=[col(k+"_"+key)[-1] for k in ("T","J1","J2")]
            b.bar(ticks+i*.178,vals,width=.34,color=color,label=label,hatch="//" if i<0 else None,
                  edgecolor="white",lw=.5)
        b.set_xticks(ticks,[r"$T_{\mu\nu}$",r"$(PJ)_{L=1}$",r"$(PJ)_{L=2}$"])
        b.set(ylim=(-.032,.014),yticks=[-.03,-.02,-.01,0,.01],xlabel=r"应力张量 $T$ 和两个 $J$ 后裔")
        b.legend(ncol=2,loc="upper center",framealpha=1,edgecolor="none",fontsize=9.5)
        c.set_title(r"应力张量后裔与母态的矩阵元比",loc="left",pad=11,fontsize=13)
        c.plot(n,col("T2_T_meas",towers),"o-",color=blue,lw=1.8,ms=6,mec="white")
        c.plot(n,col("T2_T_CPT",towers),"--",color=orange,lw=1.8)
        c.set(xticks=n,xlim=(7.8,12.23),ylim=(.53,2.24),yticks=[.6,.9,1.2,1.5,1.8,2.1],
              xlabel=r"轨道数 $N$")
        c.text(8.02,2.04,r"实测比值",color=blue)
        c.text(8.02,.98,r"一阶预期  0.836",color=orange)
        c.text(11.99,1.71,"1.965",color=blue,ha="right")
        fig.text(.029,.064,r"圆圈、方块与三角形按各自 OPE 系数换算。$P$ 表示平移生成元，$L$ 是一级后裔的角动量。右图取 $L=2$ 的应力张量后裔。",color=sub,fontsize=10.5)
        for name,dpi in [("summary.png",200),("summary.pdf",200),("preview.png",92)]:
            fig.savefig(D/name,dpi=dpi,facecolor="white")
        plt.close(fig)


if __name__=="__main__":
    render()
