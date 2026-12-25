"""One figure and an offline data viewer for the main samples."""
import csv, json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
import numpy as np
from matplotlib.font_manager import FontProperties

D=Path(__file__).resolve().parent
data=list(csv.DictReader((D/'scan.csv').open()))
d={(int(r['n']),r['sector'],float(r['theta'])):r for r in data if r['phase']=='main'}
ts=sorted(set(k[2] for k in d))
keys=['S','J','stress']
palette=['#006d9f','#ce5800','#007963']
labels=['$S$  ·  标量单态',r'$J_\mu$  ·  守恒流',r'$T_{\mu\nu}$  ·  应力张量']
mpl.rcParams.update({'font.family':'Microsoft YaHei','font.size':10,'axes.unicode_minus':False,'text.color':'#1e3145',
                     'axes.labelcolor':'#1e3145','xtick.color':'#425361','ytick.color':'#425361','mathtext.fontset':'dejavusans'})
fig=plt.figure(figsize=(14,8.6),dpi=155)
fig.text(.055,.937,'SO(5) 球面直接投影的平均符号与信噪比',weight='bold',size=20)
fig.text(.055,.892,r'$g=1$   ·   $\Delta\tau=0.04$   ·   共享正权重引导，终点按各扇区绝对权重重加权   ·   误差棒为整群删一标准误',size=11,color='#485d70')
hands=[]
for j,k in enumerate(keys):
    ax=fig.add_axes([.064+j*.315,.513,.279,.293])
    ax.set_title(labels[j],size=13,loc='left',pad=9)
    ax.axhline(0,lw=1.2,color='#748393')
    for ix,n in enumerate((3,4,5)):
        rs=[d[n,k,t] for t in ts]
        col=palette[ix];mark=['o','s','^'][ix];line=['-','--',':'][ix]
        ys=np.array([float(r['sign']) for r in rs])
        errs=np.array([float(r['se']) for r in rs])
        ax.plot(ts,ys,lw=1.5,color=col,linestyle=line)
        for ti,y,e,r in zip(ts,ys,errs,rs):
            ax.errorbar(ti,y,e,fmt=mark,color=col,ms=4.3,lw=1.15,capthick=1,capsize=2.2,mfc=col if r['weights']=='ok' else 'white')
        if not j:hands.append(Line2D([0],[0],marker=mark,lw=1.6,color=col,linestyle=line,label=f'N = {n}'))
    ax.set_xlim(.05,3.96);ax.set_ylim(-.26,1.08)
    ax.set_xticks([.16,.64,1.28,1.92,2.56,3.84],['0.16','0.64','1.28','1.92','2.56','3.84'])
    ax.set_xlabel(r'投影长度 $\Theta$',labelpad=2)
    if j==0:ax.set_ylabel('平均符号')
    ax.set_yticks([-.2,0,.2,.4,.6,.8,1])
    ax.grid(axis='y',color='#d6dee5',linewidth=.6)
    ax.set_axisbelow(True)
    ax.spines[['right','left','top']].set_visible(False)
    ax.spines['bottom'].set_color('#becad4');ax.tick_params(axis='both',labelsize=9,length=0,pad=4)
fig.legend(handles=hands,loc='upper right',bbox_to_anchor=(.978,.975),ncol=3,frameon=False,fontsize=11)
fig.text(.055,.408,'符号信噪比',size=13,weight='bold')
fig.text(.18,.408,'每格为 |平均符号| ÷ 标准误。深蓝 ≥ 5，浅蓝 3 至 5，灰色 < 3。星号和上图空心点表示群权重集中。',size=10)
ax=fig.add_axes([.107,.105,.862,.249])
ax.set_xlim(-.5,10.5);ax.set_ylim(8.5,-.5)
ax.set_yticks([]);ax.set_xticks(range(11),[f'{t:.2f}' for t in ts]);ax.xaxis.tick_top()
ax.tick_params(length=0,pad=4)
ax.spines[:].set_visible(False)
for j,k in enumerate(keys):
    for i,n in enumerate([3,4,5]):
        y=j*3+i
        if i==1:ax.text(-1.42,y,[r'$S$',r'$J_\mu$',r'$T_{\mu\nu}$'][j],ha='left',va='center',size=13)
        ax.text(-.58,y,f'N={n}',ha='right',va='center',size=9)
        for x,t in enumerate(ts):
            r=d[n,k,t]; q=float(r['snr'] or 'nan')
            bg='#165377' if q>=5 else '#b0dae7' if q>=3 else '#edf1f5'
            s='—' if not np.isfinite(q) else f'{q:.1f}' if 0.05<=q<100 else ('<0.05' if q<.05 else f'{q:,.0f}')
            if r['weights']!='ok':s+='*'
            ax.add_patch(plt.Rectangle((x-.49,y-.48),.98,.96,fc=bg,ec='white',lw=.6))
            ax.text(x,y,s,ha='center',va='center',size=9.4,color='white' if q>=5 else '#182f45')
for y in (2.5,5.5):ax.axhline(y,color='white',lw=3)
fig.text(.054,.049,'N = 3、4、5 各有 128 × 256、128 × 192、96 × 80 个群 × 粒子。不同尺寸的统计预算不同。横线表示未观察到负号，标准误为零，无法估计有限信噪比。',size=9.6,color='#485d70')
fig.savefig(D/'sign.png',dpi=155)
fig.savefig(D/'sign.pdf')
plt.close(fig)
