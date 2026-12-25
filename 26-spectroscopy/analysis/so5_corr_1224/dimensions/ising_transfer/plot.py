"""A research diagnostic figure, with underlying coordinates in paths and points."""
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
D=Path(__file__).resolve().parent
def get(name):return list(csv.DictReader((D/(name+'.csv')).open(encoding='utf8')))
def xy(rows,key):
    return np.array([[int(a['N']),float(a[key])] for a in rows]).T
def main():
    paths=get('paths')
    points=get('points')
    diag=get('diagnostics')
    cn=next(f for f in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if f in font_manager.get_font_names())
    ink,sub,blue,orange,green='#102E46','#38546B','#006497','#B14111','#006950'
    with mpl.rc_context({'font.family':[cn,'DejaVu Sans'],'pdf.fonttype':42,
                        'font.size':11,'text.color':ink,'axes.labelcolor':ink,
                        'axes.spines.top':False,'axes.spines.right':False,
                        'axes.spines.left':False,'axes.edgecolor':'#B5C4CD',
                        'xtick.color':sub,'ytick.color':sub}):
        fig,axs=plt.subplots(2,2,figsize=(11.2,8.75))
        fig.subplots_adjust(left=.071,right=.974,bottom=.143,top=.80,wspace=.202,hspace=.489)
        fig.text(.031,.934,'固定耦合后，三个低能态的有效维数均随尺寸下降',fontsize=18,weight='bold')
        fig.text(.032,.886,r'球面 SO(5) 模型  /  前三图以 $\phi$、$t$ 的一级后裔平均间距为单位，虚线为原先要求 $2D_T/D_J=3$ 的路径。',fontsize=11.2,color=sub)
        for ax in axs.flat:
            ax.tick_params(length=0,pad=5,labelsize=10.5)
            ax.grid(axis='y',color='#D9E2E9',lw=.8)
            ax.set_axisbelow(True)
            ax.set_xticks(range(5,13));ax.set_xlim(4.72,12.31)
            ax.set_xlabel('$N$',labelpad=2.5)
        for ax,key,title in zip(axs.flat,['s','phi','t'],['a   单态  $s$','b   矢量  $\\phi$','c   对称无迹张量  $t$']):
            ax.set_title(title,pad=10,loc='left',fontsize=13,weight='bold')
            for path,color,marker,ls,lab in [('old',orange,'s','--','原调谐点'),('qmc',blue,'o','-','固定 $g=0.91803$')]:
                n,v=xy([r for r in paths if r['path']==path],key)
                ax.plot(n,v,ls=ls,color=color,marker=marker,ms=5,lw=1.95,label=lab)
            ax.legend(loc='upper right',ncol=1,frameon=False,fontsize=10.2,borderaxespad=.3)
            ax.locator_params(axis='y',nbins=5)
        ax=axs[1,1]
        ax.set_title(r'd   留出检验  /  $\phi$ 三级与二级的分裂比',pad=10,loc='left',fontsize=13,weight='bold')
        ax.plot(*xy(diag,'ratio'),color=ink,marker='o',lw=2,ms=5,label='原始谱')
        for tag,color,marker,ls,lab in [('all',green,'D','--','至自旋 4'),('six',orange,'^','-.','加自旋 6')]:
            k=[r for r in points if r['label']==tag and r['tuned']=='True' and int(r['N'])>=7]
            x,y=xy(k,'ratio_pred')
            ax.plot(x,y,color=color,marker=marker,ls=ls,lw=1.75,ms=5,label=lab,markevery=range(5))
            ax.plot(x[-1],y[-1],color=color,marker=marker,mfc='white',ls='none',ms=6,mew=1.5)
        ax.set_ylim(1.68,3.77)
        ax.legend(loc='upper right',ncol=3,handletextpad=.4,columnspacing=.9,handlelength=1.7,frameon=False,fontsize=9.7)
        fig.text(.031,.070,r'固定 $g$ 采用球面 QMC 交叉点的换算值并从已有能谱插值。前三图展示有限尺寸的能隙比，仍包含后裔修正。',fontsize=10.1,color=sub)
        fig.text(.031,.032,r'图 d 取原调谐点。模型拟合 $N=7$ 至 11，自旋 6 取外部 Bootstrap 输入。空心标记为沿用 $N=11$ 自旋 4 系数的预测。',fontsize=10.1,color=sub)
        for nm,dpi in [('preview.png',120),('summary.png',205),('summary.pdf',190)]:
            fig.savefig(D/nm,dpi=dpi,facecolor='white')
        plt.close(fig)
if __name__=='__main__':main()
