"""Plots for discussion using discrete profile refits. No fitted error bars."""
import csv
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager
from matplotlib import pyplot as plt
D=Path(__file__).resolve().parent
def get(name):
    with (D/(name+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
f={r['label']:r for r in get('fits')}
ink,muted,blue,red,teal='#112D43','#41586C','#005C93','#B34716','#006451'
cn=next(a for a in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if a in font_manager.get_font_names())
with mpl.rc_context({'font.family':[cn,'DejaVu Sans'],'font.size':11,'pdf.fonttype':42,'text.color':ink,
    'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
    'axes.edgecolor':'#BDD1DB','xtick.color':muted,'ytick.color':muted}):
    fig,(a,b,c)=plt.subplots(1,3,figsize=(13.2,5.25),gridspec_kw={'width_ratios':[1,1.07,1]})
    fig.subplots_adjust(left=.06,right=.975,top=.714,bottom=.232,wspace=.27)
    fig.text(.024,.898,'球面 SO(5) 的共同临界耦合能确定到什么程度？',fontsize=18,weight='bold')
    fig.text(.025,.815,r'直接使用 ED 基态的相关比与序参量，拟合范围为 $g=0.6$ 至 $1.4$。每个候选 $g_c$ 都重新拟合其余参数。',color=muted,fontsize=11.5)
    for ax in (a,b,c):
        ax.grid(axis='y',c='#D6E2E8',lw=.8)
        ax.set_axisbelow(True);ax.tick_params(length=0,pad=4)
    for kind,col,mk,lab,ls in [('p1',blue,'o',r'固定 $p=1$','-'),('free',red,'s',r'自由 $p$','--')]:
        vals=[f['stat_'+kind+'_'+str(n)] for n in (5,6)]+[f['stat_'+kind],f['stat_'+kind+'_8']]
        a.plot([5,6,7,8],[float(r['gc']) for r in vals],ls=ls,c=col,lw=2,marker=mk,label=lab)
        profile=[r for r in f.values() if r['label'].startswith('profile_stat_'+kind+'_N11_')]
        x=[float(r['gc']) for r in profile]
        b.plot(x,[float(r['test'])*1e4 for r in profile],ls=ls,marker=mk,c=col,ms=4.3,lw=1.9,label=lab)
        if kind=='free':
            c.plot(x,[float(r['p']) for r in profile],lw=2,marker='D',ms=4,c=teal)
    a.set_xticks([5,6,7,8]);a.set_ylim(.82,2.06);a.set_xlabel(r'纳入的最小尺寸 $N_{\min}$')
    a.set_title(r'a  拟合 $g_c$  随尺寸窗口的变化',loc='left',fontsize=12.5,pad=12)
    a.legend(loc='upper right',frameon=False,fontsize=10)
    b.set_title(r'b  留出 $N=12$ 的预测误差  ($10^{-4}$)',loc='left',fontsize=12.5,pad=12)
    b.set_ylim(3,14.6)
    b.legend(loc='upper right',frameon=False,fontsize=10.2)
    c.set_title(r'c  候选 $g_c$ 对应的最优修正幂次 $p$',loc='left',fontsize=12.5,pad=12)
    c.axhline(1,c=muted,lw=1,linestyle=':')
    for ax in (b,c):
        ax.set_xticks([.6,.8,1.,1.2,1.4]);ax.set_xlabel(r'候选临界耦合 $g_c$')
    fig.text(.023,.07,r'a  最大尺寸为 12。b、c  仅用 $N=7$ 至 11 训练。误差为相关比与 $\ln m^2$ 的等权均方根残差。图中连线用于引导视线。',fontsize=10.4,color=muted)
    for nm,dpi in [('preview.png',110),('summary.pdf',175),('summary.png',205)]:fig.savefig(D/nm,dpi=dpi)
    plt.close(fig)

