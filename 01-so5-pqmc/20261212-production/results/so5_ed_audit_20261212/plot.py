"""Review figure. PNG for local viewing and a vector equivalent. No clipping or smoothing."""
import csv,json,hashlib
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np
from PIL import Image
base=Path(__file__).resolve().parent
def load(name):
    with (base/name).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
c=load('current_vs_ed.csv')
s=load('stage1_vs_ed.csv')
fnt=font_manager.FontProperties(fname='C:/Windows/Fonts/msyh.ttc').get_name()
ink='#192F46'
muted='#40556C'
blue='#005E91'
orange='#A44211'
green='#006C58'
pale='#E6EBEF'
style={'font.family':fnt,'font.size':11,'text.color':ink,'axes.labelcolor':muted,
       'axes.edgecolor':'#B3C0CC','xtick.color':muted,'ytick.color':ink,'axes.unicode_minus':False,
       'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,'mathtext.fontset':'stixsans',
       'svg.fonttype':'path','svg.hashsalt':'dqcp-audit'}
with mpl.rc_context(style):
    fig=plt.figure(figsize=(12.4,6.6),facecolor='white')
    a=fig.add_axes([.128,.225,.355,.53])
    b=fig.add_axes([.59,.225,.368,.53])
    fig.text(.035,.924,'SO(5)  |  PQMC 相对同尺寸 fuzzy sphere ED 的偏差',size=18,weight='bold')
    fig.text(.96,.931,'g = 1     /     2026-12-12',ha='right',size=11,color=muted)
    fig.text(.035,.848,'A    电流补算  ·  同一批链，三个拟合窗',size=13,weight='bold')
    fig.text(.54,.848,'B    全通道主组  ·  原拟合窗',size=13,weight='bold')
    for ax in (a,b):
        ax.axvline(0,color=ink,lw=1.1,zorder=2)
        ax.tick_params(axis='y',length=0,pad=9)
        ax.tick_params(axis='x',length=3,pad=6)
        ax.grid(axis='x',color=pale,linewidth=.8,zorder=0)
    y=np.array([5.5,4.5,3.5,2,1,0])
    a.set(ylim=(-.55,6.05),xlim=(-9.6,6.4),xticks=np.arange(-9,7,3))
    a.set_yticks(y,['N=8   主组','半步长','深投影','N=12   主组','半步长','深投影'])
    a.axhline(2.75,color='#CAD4DE',lw=.85)
    ref=np.array([float(r['ED_J']) for r in c])
    for k,e,lab,m,col,shift in [('old','old_se','旧窗','s',orange,.237),('J','chain_SE','预定主窗','o',blue,0),('tail','tail_se','窗后','^',green,-.237)]:
        x=100*(np.array([float(r[k]) for r in c])/ref-1)
        err=100*np.array([float(r[e]) for r in c])/ref
        assert np.min(x-err)>-9.6 and np.max(x+err)<6.4
        a.errorbar(x,y+shift,xerr=err,fmt=m,ms=5.8,elinewidth=1.55,mew=1.2,capsize=2.4,color=col,
                   markerfacecolor='white' if k!='J' else col,label=lab,zorder=4)
    a.legend(ncol=3,frameon=False,loc='lower center',bbox_to_anchor=(.48,1.014),borderaxespad=0,fontsize=10,handletextpad=.5)
    a.set_xlabel(r'$100\,(E_J^{\rm PQMC}/E_J^{\rm ED}-1)$   (%)',labelpad=7,fontsize=12)
    keys=['energy','m2','phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT','E_S','DeltaS_J']
    labels=['E','m^2',r'E_\phi',r'E_{\partial\phi}',r'E_{\partial^2\phi}',r'E_J',r'E_{\partial J}','E_T',r'E_{\partial T}','E_S','2E_S/E_J']
    for off in [-2.5,2.5]:
        b.axvline(off,color='#7F8E9D',lw=.9,ls=(0,(4,3)))
    b.set(ylim=(-.62,10.62),xlim=(-3.2,6.55),xticks=[-2.5,0,2.5,5])
    y=np.arange(10,-1,-1)
    b.set_yticks(y,['$'+lab+'$' for lab in labels],fontsize=12)
    for n,shift,m,col in [(8,.135,'o',blue),(12,-.135,'D',orange)]:
        values={r['quantity']:float(r['signed_z']) for r in s if int(r['N'])==n and r['arm']=='main' and r['signed_z']}
        x=[values[k] for k in keys]
        b.scatter(x,y+shift,s=37,marker=m,c=col,edgecolors='white',lw=.7,label='N='+str(n),zorder=4)
    b.legend(ncol=2,frameon=False,loc='lower center',bbox_to_anchor=(.50,1.014),borderaxespad=0,fontsize=10,handletextpad=.3)
    b.set_xlabel(r'$(\mathrm{PQMC}-\mathrm{ED})\,/\,\mathrm{SE}$',labelpad=7,fontsize=12)
    fig.text(.035,.081,'A   误差线为整链 jackknife 的 ±1 SE。N=8 每组 1,024 条链，N=12 每组 1,536 条。同组窗口共享样本。',color=muted,size=10)
    fig.text(.035,.035,'B   N=8 使用已保存的 256/512 条链，N=12 使用 512/512 条。虚线标出 ±2.5 SE，未校正多重比较。两图的零线均为 ED。',color=muted,size=10)
    for fmt in ('png','svg'):
        fig.savefig(base/('ed_comparison.'+fmt),dpi=160,facecolor='white',metadata={'Title':'SO(5) PQMC and ED at g=1'})
    plt.close(fig)
with Image.open(base/'ed_comparison.png') as im:
    print(im.size,im.info.get('dpi'),im.mode)
    assert im.size==(1984,1056)
    meta=dict(size=im.size,dpi=im.info.get('dpi'),mpl=mpl.__version__,font=fnt,
              sha256={name:hashlib.sha256((base/name).read_bytes()).hexdigest() for name in
                      ('current_vs_ed.csv','stage1_vs_ed.csv','ed_comparison.png','ed_comparison.svg')})
(base/'figure_meta.json').write_text(json.dumps(meta,indent=2))

