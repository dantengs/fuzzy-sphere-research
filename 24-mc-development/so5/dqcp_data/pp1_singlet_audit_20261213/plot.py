"""Windows, draw every original k and every five-point window without selecting a plateau."""
from pathlib import Path
import csv,sys,hashlib,json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image
out=Path(sys.argv[1])
with (out/'points.csv').open() as f:
    p={(int(r['N']),int(r['j'])):r for r in csv.DictReader(f) if r['slices']=='384' and r['k']=='0'}
with (out/'windows.csv').open() as f:
    w={(int(r['N']),int(r['k']),int(r['j'])):r for r in csv.DictReader(f) if r['method']=='direct'}
assert len(w)==120 and len(p)==34
cn=FontProperties(fname='C:/Windows/Fonts/msyh.ttc')
bold=FontProperties(fname='C:/Windows/Fonts/msyhbd.ttc')
ink='#163348'
cmap=LinearSegmentedColormap.from_list('fraction',['#f4f7f8','#b8d6e5','#416a87','#0b2a41'])
with mpl.rc_context({'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'#8093a0',
                     'font.size':10,'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False}):
    fig,axes=plt.subplots(2,2,figsize=(13.2,8.3),gridspec_kw={'height_ratios':[1,1.12]})
    fig.subplots_adjust(left=.072,bottom=.18,right=.973,top=.82,hspace=.59,wspace=.14)
    fig.text(.03,.935,'单态测量的两个异常',fontproperties=bold,fontsize=20)
    fig.text(.03,.876,r'① 接触配对密度的连通关联 $C_{00}(\tau)$。精确平均应非负，误差棒为整链删一标准误。',fontproperties=cn,fontsize=12)
    fig.text(.03,.465,r'② 五点窗内至少有一个关联值非正的重抽比例（%）。数值越大，越常无法取对数。',fontproperties=cn,fontsize=12)
    for col,n in enumerate((8,12)):
        ax=axes[0,col]
        vals=np.array([[float(p[n,j][key]) for j in range(17)] for key in ['tau','c','se']])
        ax.grid(axis='y',color='#e2e8ec')
        ax.axhline(0,color='#243e50',ls='--',lw=1)
        ax.errorbar(*vals,fmt='o',capsize=3,ms=5,elinewidth=1.3,color='#006289' if not col else '#a64209')
        ax.set_xlim(-.045,1.325)
        ax.set_xticks(np.arange(9)*.16)
        ax.set_ylim(-5.2,6.4)
        ax.set_xlabel(r'虚时间间隔 $\tau$',fontproperties=cn,fontsize=11)
        ax.set_title(f'N = {n}',fontsize=13,color=ink)
        ax=axes[1,col]
        a=np.array([[int(w[n,k,j]['missing_boot'])*100/8192 for j in range(1,13)] for k in range(0,n,2)])
        ax.imshow(a,vmin=0,vmax=100,cmap=cmap,interpolation='nearest',aspect='auto')
        for (i,j),v in np.ndenumerate(a):
            label='0' if v==0 else '100' if v==100 else '<1' if v<1 else '>99' if v>99 else str(int(round(v)))
            ax.text(j,i,label,ha='center',va='center',fontsize=10,color='white' if v>=62 else '#081a26')
        ax.set_xticks(range(12),[f'{j*.08:.2f}' for j in range(1,13)],fontsize=9)
        ax.set_yticks(range(n//2),[rf'$O_{{{k}}}$' for k in range(0,n,2)],fontsize=11)
        ax.set_xlabel(r'拟合窗起点 $\tau_{\min}$',fontproperties=cn,fontsize=11)
        ax.tick_params(length=0,pad=6)
    fig.text(.035,.077,r'每个尺寸 384 条链，8,192 次整链重抽。$O_k$ 为相对角动量 $k$ 的配对密度。窗口宽度 0.32，时间单位 $\hbar/V_0$。',fontproperties=cn,fontsize=11)
    fig.text(.035,.034,'百分比取整，0 和 100 为精确端点。全部关联值为正时也可能拟合出负能隙，此类情况单列在数据表中。',fontproperties=cn,fontsize=10)
    for ext in ('pdf','png'):
        dest=out/('singlet.'+ext)
        assert not dest.exists()
        fig.savefig(dest,dpi=125)
    plt.close(fig)
with Image.open(out/'singlet.png') as im:
    data=dict(size=im.size,dpi=im.info['dpi'],mpl=mpl.__version__,numpy=np.__version__,
              hashes={f:hashlib.sha256((out/f).read_bytes()).hexdigest() for f in ['points.csv','windows.csv']})
    im.verify()
(out/'figure.json').write_text(json.dumps(data,indent=2))
