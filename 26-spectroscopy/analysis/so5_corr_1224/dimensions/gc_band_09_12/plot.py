"""Descriptive finite-size plots, with model sensitivity shown separately."""
from pathlib import Path
import csv, numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager,pyplot as plt
D=Path(__file__).resolve().parent
def data(name):
    with (D/(name+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
raw=data('observations')
fit=[r for r in data('conditional') if r['group']=='all' and r['window']=='local']
ink,sub,blue,orange,teal,plum='#122E43','#425C6C','#075E9A','#B3420B','#006C5B','#76448B'
cn=next(a for a in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if a in font_manager.get_font_names())
with mpl.rc_context({'font.family':[cn,'DejaVu Sans'],'font.size':11,'pdf.fonttype':42,'text.color':ink,
    'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
    'axes.edgecolor':'#BDD1DB','xtick.color':sub,'ytick.color':sub}):
    fig,axs=plt.subplots(2,3,figsize=(12.1,7.55))
    fig.subplots_adjust(left=.061,right=.979,bottom=.163,top=.796,wspace=.22,hspace=.93)
    fig.text(.026,.925,r'球面 SO(5)  |  固定耦合下的有效维数与临界点假设',weight='bold',fontsize=18)
    fig.text(.027,.859,r'01   ED 实测的有限尺寸趋势',weight='bold',fontsize=13)
    fig.text(.027,.482,r'02   设定 $g_c$ 后的联合拟合截距',weight='bold',fontsize=13)
    for j,(k,title) in enumerate([('s',r'单态  $\Delta_s$'),('phi',r'矢量  $\Delta_\phi$'),('t',r'对称无迹张量  $\Delta_t$')]):
        a,b=axs[:,j]
        for ax in (a,b):
            ax.grid(axis='y',c='#D6E2E8',lw=.75)
            ax.set_axisbelow(True);ax.tick_params(length=0,pad=4,labelsize=10.3)
            ax.set_title(title,fontsize=12,loc='left',pad=5.5)
            ax.locator_params(axis='y',nbins=5)
        for g,c,m,ls in zip([.9,1.,1.1,1.2],[blue,teal,plum,orange],['o','s','D','^'],['-','--','-.',':']):
            q=[r for r in raw if float(r['g'])==g]
            a.plot([int(r['N']) for r in q],[float(r[k+'_Pphi']) for r in q],color=c,marker=m,ls=ls,ms=4.6,lw=1.8,label=f'$g={g:.1f}$')
        a.set_xticks(range(5,13))
        a.set_xlabel('$N$',labelpad=1)
        for model,c,ls,lab in [('p1',blue,'-','固定 $p=1$'),('free',orange,'--','自由拟合 $p$')]:
            q=[r for r in fit if r['model']==model]
            b.plot([float(r['gc']) for r in q],[float(r['ds' if k=='s' else k]) for r in q],color=c,ls=ls,lw=2.2,label=lab)
        b.set_xticks([.9,1.,1.1,1.2])
        b.set_xlabel(r'假定的 $g_c$',labelpad=1)
    for ax,height,n in [(axs[0,0],.872,4),(axs[1,0],.497,2)]:
        fig.legend(*ax.get_legend_handles_labels(),loc='center right',bbox_to_anchor=(.982,height),ncol=n,
                   frameon=False,handletextpad=.55,columnspacing=1.45,fontsize=10.8)
    fig.text(.027,.071,r'上排以 $\partial\phi$ 与 $\phi$ 的能级间距为单位，线段只连接相邻尺寸。下排取 $N=7$ 至 12 和上排四个实测耦合点。',fontsize=10.6,color=sub)
    fig.text(.027,.029,r'下排每隔 0.01 设定一个候选 $g_c$，重拟基态和能谱。两条曲线展示有限尺寸修正 $N^{-p}$ 的模型依赖，不代表置信区间。',fontsize=10.6,color=sub)
    for nm,dpi in [('preview.png',110),('summary.pdf',170),('summary.png',200)]:fig.savefig(D/nm,dpi=dpi,facecolor='white')
    plt.close(fig)
