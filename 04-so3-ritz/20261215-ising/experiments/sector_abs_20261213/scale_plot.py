"""Show equal-budget comparisons using the same N=3 measurements in each panel."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
d=Path(__file__).resolve().parent
rows=list(csv.DictReader((d/'scaled.csv').open()))
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'text.color':'#193047','axes.labelcolor':'#193047','xtick.color':'#36546a','ytick.color':'#36546a','mathtext.fontset':'dejavusans','font.size':11})
fig,axs=plt.subplots(1,2,figsize=(11.8,5.35),sharey=True)
fig.subplots_adjust(left=.082,right=.97,bottom=.28,top=.741,wspace=.135)
fig.text(.048,.91,'相同样本预算下，投影长度怎样影响尺寸趋势？',fontsize=17,weight='bold')
fig.text(.049,.845,r'$g=1$    ·    $\Delta\tau=0.04$    ·    每个尺寸 128 个独立群，每群 128 个粒子    ·    误差棒为一个标准误',fontsize=10,color='#476377')
for i,ax in enumerate(axs):
    col=('common_theta','scaled_base_theta')[i]
    ax.set_title(('固定投影长度',r'近似固定 $\Theta/\sqrt{N}$')[i],loc='left',fontsize=12,weight='bold',pad=9)
    for j,(op,lab,c,m) in enumerate(zip(['S','J','stress'],['$S$','$J_{\\mu}$','$T_{\\mu\\nu}$'],['#00679a','#cc5b09','#087c62'],['o','s','^'])):
        a=[r for r in rows if r[col]=='0.64' and r['sector']==op]
        assert [int(r['n']) for r in a]==[3,4,5]
        x=np.arange(3)+(j-1)*.052
        y=[float(r['sign']) for r in a]; e=[float(r['se']) for r in a]
        ax.errorbar(x,y,yerr=e,label=lab,color=c,marker=m,linestyle=['-','--',':'][j],lw=1.65,ms=6,capsize=3,elinewidth=1.3)
    ax.set_xticks(range(3),[f"N = {r['n']}\nΘ = {float(r['theta']):.2f}" for r in a])
    ax.set_xlim(-.22,2.22); ax.set_ylim(0,.62)
    ax.set_axisbelow(True);ax.grid(axis='y',lw=.7,color='#d9e3ea')
    ax.spines[['top','right','left']].set_visible(False);ax.spines['bottom'].set_color('#bccdda')
    ax.tick_params(length=0,pad=6)
    if i==0:ax.set_ylabel('平均符号')
    else:ax.legend(loc='upper right',frameon=False,ncol=3,borderaxespad=0.3,columnspacing=1.3)
fig.text(.05,.09,'两图共用 N = 3 的样本。右图按 √(N/3) 放大投影长度，再就近取整到时间片。',fontsize=10)
fig.text(.05,.035,'该缩放使各通道的 Θ × 能隙在三个尺寸间更接近。不同通道的标记略微错开，便于查看误差棒。',fontsize=10)
fig.savefig(d/'scale.png',dpi=165)
fig.savefig(d/'scale.pdf')
