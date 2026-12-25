"""N14 matched AB comparisons. Draw only measurements validated by report.py."""
from pathlib import Path
import sys
from report import OUT,require,tables

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"calibration"))
from figures import mpl,plt,settings,finish,NAVY,BLUE,GREY,Patch


def render():
    bills=tables()["costs"]
    pairs=list(zip(bills[:3],bills[3:]))
    require(all(a["role"]==b["role"] and a["job"]==b["job"] for a,b in pairs),"not paired")
    keys=[("six_net_s",3600,5.6,"前六扫净耗时","小时"),
          ("wall_s",3600,8.4,"至首次达标的整程耗时","小时"),
          ("peak_gib",1,129,"单进程峰值内存","GiB")]
    title="N = 14    同一耦合点的三路复算"
    colors=(GREY,BLUE)
    with mpl.rc_context(settings()):
        fig,axes=plt.subplots(1,3,figsize=(13.2,5.05))
        fig.subplots_adjust(left=.084,right=.987,top=.72,bottom=.238,wspace=.21)
        fig.text(.026,.921,title,fontsize=19,weight="bold")
        fig.text(.026,.855,"g = 1.0817476082     /     每路 32 个物理核     /     EPYC 9755     /     每种设置各 1 次",
                 fontsize=10.5,color=GREY)
        fig.legend(handles=[Patch(facecolor="white",edgecolor=GREY,hatch="///",label="原设置 A"),
                            Patch(facecolor=BLUE,label="候选 B")],
                   loc="upper right",bbox_to_anchor=(.982,.975),ncol=2,fontsize=12)
        for col,(ax,(key,scale,xmax,label,unit)) in enumerate(zip(axes,keys)):
            ax.set_title(label,loc="left",fontsize=12)
            ax.set_xlim(0,xmax)
            ax.set_ylim(-.52,2.5)
            ax.set_yticks([2,1,0],["真空与 S","J","T"] if col==0 else [""]*3,fontsize=12,color=NAVY)
            ax.yaxis.grid(False)
            ax.tick_params(axis="y",length=0,pad=9)
            ax.set_xlabel(unit,loc="right")
            ax.spines["bottom"].set_visible(False)
            ax.set_xticks(([0,1,2,3,4,5],[0,2,4,6,8],[0,30,60,90,120])[col])
            for k,rows in enumerate(pairs):
                for j,r in enumerate(rows):
                    value=r[key]/scale
                    y=2-k+(.17 if j==0 else -.17)
                    ax.barh(y,value,height=.27,facecolor="white" if j==0 else BLUE,
                            edgecolor=colors[j],linewidth=1,hatch="////" if j==0 else None)
                    suffix=f"   {r['sweeps']} 扫" if col==1 else ""
                    ax.text(value+.022*xmax,y,f"{value:.2f}"+suffix,va="center",fontsize=9.6,
                            color=NAVY if j==0 else BLUE)
        fig.text(.026,.111,"T 的前六扫节时 34.2%。候选少做两扫，至达标整程节时 49.4%。双根和 J 的整程分别节时 4.3% 和 18.0%。",
                 fontsize=10.7,weight="bold")
        fig.text(.026,.042,"净扫不含独立读数和存档。整程包含恢复、求解、读数和存档。三个通道分别计时，峰值不能直接相加为实测并发内存。",
                 color=GREY,fontsize=9.7)
        finish(fig,OUT/"n14.png",title+"；各通道 A、B 的实际数据见同目录 costs.csv。")


if __name__=="__main__":
    render()
