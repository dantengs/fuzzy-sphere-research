"""Static research summary. Windows change the fit, not independently sampled errors."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import ScalarFormatter
import numpy as np
from cpt import REF
def plot():
    base={r['name']:r for r in csv.DictReader(open('fits.csv'))}
    hold={r['level']:r for r in csv.DictReader(open('hold_big.csv')) if r['name']=='test17_E6_box'}
    cn=next(f for f in ['Microsoft YaHei','Noto Sans CJK SC','SimHei','DejaVu Sans'] if f in font_manager.get_font_names())
    ink,sub,blue,gold,green,red='#132F48','#425B6A','#005E96','#B44B17','#007258','#923459'
    mpl.rcParams.update({'font.family':[cn,'DejaVu Sans'],'pdf.fonttype':42,
                       'font.size':11,'text.color':ink,'axes.labelcolor':ink,
                       'axes.spines.top':False,'axes.spines.right':False,
                       'axes.spines.left':False,'axes.edgecolor':'#BAC8CE',
                       'xtick.color':sub,'ytick.color':sub,'axes.unicode_minus':False})
    fig,(a,b,c)=plt.subplots(1,3,figsize=(14.5,6.12))
    fig.subplots_adjust(left=.059,right=.982,bottom=.24,top=.696,wspace=.31)
    fig.text(.022,.918,'3D Ising 球面能谱   /   自由拟合的维数与留出后裔检验',weight='bold',fontsize=18)
    fig.text(.022,.851,r'左、中图改变最小轨道数，最大取 $N=32$。右图只用 $N\leq17$ 确定参数，再检验四个大尺寸。',color=sub,fontsize=11.5)
    for ax in (a,b,c):
        ax.tick_params(length=0,pad=6,labelsize=10)
        ax.grid(axis='y',color='#D9E2E9',lw=.8)
        ax.set_axisbelow(True)
        ax.minorticks_off()
    n=np.arange(8,17,2)
    for i,(ax,key,title) in enumerate([(a,'sigma',r'序参量  $\Delta_\sigma$'),(b,'epsilon',r'能量算符  $\Delta_\epsilon$')]):
        ax.set_title(title,loc='left',pad=12,fontsize=13)
        ax.axhline(REF[i],ls='--',lw=1.7,c=ink,label='Bootstrap 参考值')
        for q,m,col,ls,lb in [('no_scan','s',gold,'-.',r'仅 $h=3.16$'),('win','o',blue,'-',r'加横场扫描'),('OPE_FFK3_E6_','^',green,'none',r'加扫描，换用 FFK 的 OPE')]:
            points=[(x,float(base[q+str(x)][key])) for x in n if q+str(x) in base]
            xx,yy=zip(*points)
            ax.plot(xx,yy,c=col,lw=2,ls=ls,marker=m,mfc='white' if q!='win' else col,ms=6.8,mew=1.6,label=lb)
        ax.set(xlabel=r'拟合下限 $N_{\min}$',xticks=n,xlim=(7.5,16.5))
    a.set(ylim=(.5095,.5305),yticks=[.51,.515,.52,.525,.53])
    b.set(ylim=(1.4025,1.4144),yticks=[1.404,1.406,1.408,1.410,1.412,1.414])
    a.legend(loc='lower left',bbox_to_anchor=(-.076,1.107),frameon=False,ncol=4,fontsize=10,handletextpad=.5,columnspacing=1.03)
    c.set_title('未参与拟合的后裔  ·  绝对误差',loc='left',pad=12,fontsize=13)
    ns=[20,24,28,32]
    for l,label,col,m,ls in [('e1',r'$P\epsilon$',blue,'o','-'),('e22',r'$(P^2\epsilon)_2$',green,'s','-'),('s33',r'$(P^3\sigma)_3$',gold,'^','-'),('e31',r'$P\nabla^2\epsilon$',red,'D','--')]:
        c.plot(ns,[abs(float(hold[l]['N'+str(x)])) for x in ns],marker=m,mfc='white',mew=1.6,color=col,lw=2,ls=ls,ms=6,label=label)
    c.set(yscale='log',xticks=ns,xlim=(19,33),ylim=(.00029,.165),yticks=[.0005,.001,.005,.01,.05,.1],xlabel=r'检验尺寸 $N$   ·   对数纵轴')
    c.minorticks_off()
    c.set_yticklabels(['0.0005','0.001','0.005','0.01','0.05','0.1'])
    c.legend(loc='lower left',bbox_to_anchor=(-.065,1.11),ncol=4,frameon=False,fontsize=10.3,columnspacing=.85,handlelength=1.32,handletextpad=.3)
    fig.text(.023,.115,r'扩展模型含 $\epsilon,\epsilon^\prime,T^\prime,C_4,C_6$ 和曲率项，另用 $\nabla^2\sigma$ 约束拟合。横场扫描来自 $N=17$，FFK 的 OPE 由 $N=14,15,16$ 外推。',color=sub,fontsize=10.6)
    fig.text(.023,.05,r'能谱来自 Läuchli 等图 8 和图 10。右图用同尺寸的五个定标能隙消去总能标，三条实线为主检验，虚线检验可能混合的态。',color=sub,fontsize=10.6)
    for k,dpi in [('summary.png',260),('preview.png',104),('summary.pdf',300)]:
        fig.savefig(k,dpi=dpi,facecolor='white')
    plt.close(fig)
if __name__=='__main__':plot()
