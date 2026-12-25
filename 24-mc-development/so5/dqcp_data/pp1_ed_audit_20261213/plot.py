"""Windows overview of all adjacent PP1 native five-point windows. No fitting."""
import csv, sys, hashlib, json
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.font_manager import FontProperties
from PIL import Image
import numpy as np

d=Path(sys.argv[1])
src=d/'compared.csv'
cn=FontProperties(fname='C:/Windows/Fonts/msyh.ttc')
bold=FontProperties(fname='C:/Windows/Fonts/msyhbd.ttc')
items=[('phi_perp',r'\phi_\perp'), ('phi_para',r'\phi_\parallel'), ('dphi',r'\partial\phi'),
       ('ddphi',r'\partial^2\phi'),('current_J','J'),('dJ',r'\partial J'),('tensor_T','T'),('dT',r'\partial T')]
with src.open() as f:
    obs={(r['channel'],r['n'],int(r['window'])):r for r in csv.DictReader(f)
         if r['sample']=='all' and r['window'].isdigit()}
ink='#163548'
style=[('8','o','#006387'),('12','s','#AE460B')]
with mpl.rc_context({'font.size':10,'text.color':ink,'xtick.color':ink,'ytick.color':ink,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8EA0A7',
                     'pdf.fonttype':42}):
    fig,axes=plt.subplots(2,4,figsize=(13.6,7.2))
    fig.subplots_adjust(left=.078,right=.984,top=.789,bottom=.193,wspace=.29,hspace=.45)
    fig.text(.035,.927,'原算符的能隙估计随拟合窗变化',fontproperties=bold,fontsize=20)
    fig.text(.035,.865,'五点对数斜率相对精确对角化（ED）的偏差，虚线为零。各图纵轴刻度不同。',fontproperties=cn,fontsize=12)
    fig.legend(handles=[Line2D([],[],color=c,marker=m,ls='none',markersize=7,label='N = '+n)
                        for n,m,c in style],loc='upper right',bbox_to_anchor=(.97,.966),ncol=2,frameon=False,fontsize=13)
    for (k,title),ax in zip(items,axes.flat):
        ax.set_title('$'+title+'$',fontsize=16,pad=5,color=ink)
        ax.grid(axis='y',color='#E3EAED',lw=.75)
        ax.axhline(0,ls='--',lw=1,color='#526570')
        for n,m,c in style:
            a=[obs[k,n,j] for j in range(1,13)]
            assert all(r['se'] and r['failed_deletions']=='0' for r in a)
            x,y,e=np.array([(float(r['tau_lo']),100*float(r['delta'])/float(r['reference']),
                             100*float(r['se'])/float(r['reference'])) for r in a]).T
            ax.errorbar(x,y,e,fmt=m,color=c,ms=4.9,mfc='white' if n=='12' else c,elinewidth=1.1,capsize=2.2)
        ax.set_xticks([.08,.32,.56,.80,.96])
        ax.set_xlim(.025,1.015)
        ax.margins(y=.11)
    fig.text(.021,.5,'能隙相对偏差（%）',rotation=90,va='center',ha='center',fontproperties=cn,fontsize=13)
    fig.text(.52,.108,r'拟合窗起点  $\tau_{\min}$    （窗口宽度 0.32，时间单位 $\hbar/V_0$）',ha='center',fontproperties=cn,fontsize=12)
    fig.text(.035,.033,r'每个尺寸 384 条链，误差棒为整链删一标准误。重叠窗高度相关。$\phi_\parallel$ 使用对称极限的向量参照。单态另见明细表。',fontproperties=cn,fontsize=10.7)
    for ext in ('pdf','png'):
        f=d/('windows.'+ext)
        assert not f.exists()
        fig.savefig(f,dpi=141)
    plt.close(fig)
with Image.open(d/'windows.png') as im:
    m=dict(size=im.size,dpi=im.info['dpi'],matplotlib=mpl.__version__,numpy=np.__version__,
        source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),points=192)
    im.verify()
(d/'figure.json').write_text(json.dumps(m,indent=2))
