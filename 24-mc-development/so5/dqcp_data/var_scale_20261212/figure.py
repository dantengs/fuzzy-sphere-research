"""General comparison for screen and PDF. Read ED only after fitting and integrity checks."""
import csv,json,hashlib,sys
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image

D=Path(__file__).resolve().parent
source=D.parents[1]/'results/so5_ed_audit_20261212/ed.json'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
labels={'phi_perp':r'$\phi_\perp$','dJ':r'$\partial J$','tensor_T':r'$T$','dT':r'$\partial T$'}
styles=[('historical','旧 V2','#4D5462','s'),('all','新链全样本原算符','#147657','^'),
        ('baseline','验证组原算符','#0069A4','o'),('optimized','验证组变分投影','#B54B00','D')]
def main():
    data=json.loads((D/'paired.json').read_text(encoding='utf-8'))
    ed=json.loads(source.read_text(encoding='utf-8'))['values']
    export=[]
    with mpl.rc_context({'font.sans-serif':['Microsoft YaHei','DejaVu Sans'],'font.size':11,
        'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,
        'axes.spines.bottom':False,'axes.spines.left':False,'text.color':'#162e42',
        'axes.labelcolor':'#162e42','xtick.color':'#34475B','ytick.color':'#162e42',
        'pdf.fonttype':42,'svg.fonttype':'path'}):
        fig,axs=plt.subplots(1,2,figsize=(11.2,6.5),sharex=True)
        fig.subplots_adjust(left=.085,right=.975,top=.735,bottom=.205,wspace=.20)
        fig.text(.045,.935,'同窗有效能隙与精确对角化的偏差',fontsize=18,fontweight='bold',va='center')
        fig.text(.045,.878,'四锚点平均  /  绝对能隙  /  g = 1  /  Δτ = 0.04  /  误差线为逐链 jackknife 的 ±1 个标准误',fontsize=10.6)
        handles=[Line2D([],[],marker=m,ms=6,linestyle='none',color=c,label=title) for _,title,c,m in styles]
        handles.append(Line2D([],[],marker='D',ms=6,color=styles[3][2],mfc='white',linestyle='none',label='投影未通过平台检查'))
        fig.legend(handles=handles,loc='center left',bbox_to_anchor=(.034,.832),frameon=False,ncol=5,
                   columnspacing=1.2,handlelength=1.3,handletextpad=.45,fontsize=10)
        ranges=[0.]
        for ax,n in zip(axs,['8','12']):
            r=data[n]
            assert r['complete'] and sha(D/f'new{n}.npz')==data['sha256'][f'new{n}.npz']
            lo,hi=r['window']
            ax.set_title(f'N = {n}    窗口 {lo:.2f}–{hi:.2f}',fontsize=12.5,pad=9,fontweight='bold')
            ax.set_yticks([3,2,1,0],labels.values(),fontsize=15)
            ax.set_ylim(-.5,3.5)
            ax.tick_params(length=0,pad=5)
            ax.grid(axis='x',color='#E5EAEF',lw=.7,zorder=0)
            ax.axvline(0,color='#516579',linestyle='--',lw=1,zorder=1)
            ax.set_xlabel('相对 ED 的偏差（%）',labelpad=7)
            for j,(key,label) in enumerate(labels.items()):
                if j%2==0:ax.axhspan(2.5-j,3.5-j,color='#F3F6F9',zorder=-1)
                c=r['channels'][key]
                fits=c['ols']['original']
                ref=ed[n][key]
                for k,(method,title,col,m) in enumerate(styles):
                    item=fits[method]
                    yy=3-j+.27-.18*k
                    status=c['native'].get('reason',c['native']['status']) if method=='optimized' else ''
                    if 'value' not in item:
                        ax.text(.99,yy,'未解',ha='right',va='center',color=col,transform=ax.get_yaxis_transform(),fontsize=9)
                        export.append([n,key,method,ref,'','','','',status])
                        continue
                    x=100*(item['value']/ref-1)
                    e=100*item['se']/ref
                    ranges.extend([x-e,x+e])
                    ax.errorbar(x,yy,xerr=e,fmt=m,mfc='white' if status and status!='CONSISTENT' else col,
                                color=col,ms=5.5,mew=1.3,capsize=2.7,elinewidth=1.5,zorder=3)
                    export.append([n,key,method,ref,item['value'],item['se'],x,e,status])
        pad=.07*np.ptp(ranges)
        axs[0].set_xlim(min(ranges)-pad,max(ranges)+pad)
        fig.text(.045,.075,'N=8 使用 128 条训练链和 256 条验证链，N=12 使用 256 条训练链和 512 条验证链。旧 V2 各有 256、512 条链。',fontsize=9.7)
        fig.text(.045,.032,'纵向错开仅为便于阅读。同一组数据的估计相关。ED 仅作外部参照，偏差还可能含有限时间窗、投影长度和步长效应。',fontsize=9.7)
        for ext in ('png','pdf','svg'):
            fig.savefig(D/f'comparison.{ext}',dpi=180,facecolor='white')
        plt.close(fig)
    with (D/'figure_data.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.writer(f)
        w.writerow(['N','channel','method','ED','gap','SE','difference_percent','SE_percent','projected_check'])
        w.writerows(export)
    with Image.open(D/'comparison.png') as im:
        meta=dict(size=im.size,dpi=im.info.get('dpi'),mode=im.mode,matplotlib=mpl.__version__,numpy=np.__version__)
    meta['files']={p.name:[p.stat().st_size,sha(p)] for p in [D/'paired.json',source,D/'figure_data.csv',*D.glob('comparison.*')]}
    (D/'figure_meta.json').write_text(json.dumps(meta,indent=2))
if __name__=='__main__':main()
