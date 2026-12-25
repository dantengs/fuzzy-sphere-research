"""Exploratory audit plots. Source tables and dimensions are recorded with the figures."""
from pathlib import Path
import csv,hashlib,json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from PIL import Image
import numpy as np
base=Path(__file__).resolve().parent
def read(f):
    with (base/f).open(encoding='utf-8-sig') as stream:return list(csv.DictReader(stream))
def sha(f):return hashlib.sha256((base/f).read_bytes()).hexdigest()
fnt=font_manager.FontProperties(fname='C:/Windows/Fonts/msyh.ttc').get_name()
ink='#142C43';muted='#3F576C';grid='#DFE6EB'
blue='#005F94';orange='#AC4613';green='#006A57'
style={'font.family':fnt,'font.size':11,'text.color':ink,'axes.labelcolor':muted,
       'axes.edgecolor':'#B3C0CC','xtick.color':muted,'ytick.color':ink,'axes.unicode_minus':False,
       'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,'mathtext.fontset':'stix',
       'svg.fonttype':'path','svg.hashsalt':'dqcp-reanalysis'}
table={(r['arm'],r['ch']):r for r in read('comparison.csv') if r['N']=='12'}
labels=dict(phi_perp=r'$E_\phi$',dJ=r'$E_{\partial J}$',tensor_T=r'$E_T$',dT=r'$E_{\partial T}$')
styles=[('original','原窗单指数   0.28–0.72',orange,'s'),('delayed','后移单指数   0.48–0.92',blue,'^'),('gls','相关双指数   0.04–1.00',green,'o')]
meta={'version':mpl.__version__,'font':fnt,'source':{f:sha(f) for f in ('comparison.csv','ensembles.jsonl','chain_jk.jsonl')}}
def save(fig,name):
    for ext in ['png','svg']:
        f=name+'.'+ext
        fig.savefig(base/f,dpi=150,facecolor='white',metadata={'Title':'SO(5) PQMC / N=12, g=1'})
        meta[f]=sha(f)
    plt.close(fig)
    with Image.open(base/(name+'.png')) as im:meta[name]={'pixels':im.size,'dpi':im.info['dpi']}
with mpl.rc_context(style):
    fig=plt.figure(figsize=(12,6.35))
    a=fig.add_axes([.128,.222,.428,.53])
    b=fig.add_axes([.675,.222,.285,.53])
    fig.text(.04,.923,'N = 12    能隙估计离 ED 还有多远？',weight='bold',size=18)
    fig.text(.965,.93,'SO(5)    /    g = 1',ha='right',color=muted,size=11)
    fig.text(.045,.79,r'A    $\phi$、$T$ 和 $\partial T$',weight='bold',size=13)
    fig.text(.61,.79,r'B    $\partial J$    ·    横轴量程更宽',weight='bold',size=13)
    for ax,channels,lim,ticks in [(a,['phi_perp','tensor_T','dT'],[-.9,3.25],np.arange(-.5,3.1,.5)),(b,['dJ'],[-17,5.7],[-15,-10,-5,0,5])]:
        many=len(channels)>1
        ax.set_xlim(*lim)
        ax.set_xticks(ticks)
        ax.axvline(0,lw=1.35,color=ink)
        ax.grid(axis='x',color=grid,lw=.75)
        ax.set_axisbelow(True)
        ax.tick_params(axis='y',length=0,pad=10)
        ax.set_xlabel('相对 ED 的偏差  (%)',labelpad=6)
        names=[];pos=[]
        for i,ch in enumerate(channels):
            if i:ax.axhline(5.56-2.45*i,color='#BDCCD6',lw=.9)
            for j,arm in enumerate(['main','pooled']):
                y=4.83-2.45*i-j if many else 1-j
                row=table[arm,ch]
                names.append((labels[ch]+'   ' if not j else '')+['512 链','768 链'][j])
                pos.append(y)
                for off,(m,name,col,mark) in zip([.25,0,-.25],styles):
                    val=100*float(row[m+'_diff'])/float(row['ED'])
                    err=100*float(row[m+'_se'])/float(row['ED'])
                    assert val-err>lim[0] and val+err<lim[1]
                    ax.errorbar(val,y+off,xerr=err,capsize=2.8,fmt=mark,color=col,ms=5.8,elinewidth=1.4,
                                markerfacecolor=col if m=='gls' else 'white',mew=1.3,label=name if many and not i+j else None)
                    if not many:
                        ax.text(-16.5,y+off+.09 if m=='gls' else y+off,
                                f'{val:+.2f} ± {err:.2f}%',ha='left',va='center',color=col,size=10)
        ax.set_yticks(pos,names)
        ax.set_ylim(min(pos)-.52,max(pos)+.52)
    fig.legend(ncol=3,frameon=False,loc='center',bbox_to_anchor=(.495,.875),fontsize=11,columnspacing=3)
    fig.text(.04,.081,'误差线表示逐链删一的 ±1 个统计标准误。768 链含主组 512 链和零场初态 256 链，两个样本有重叠。',size=10,color=muted)
    fig.text(.04,.036,r'零线为同尺寸 ED。右图保留 $\partial J$ 的不稳定解，合并后双指数的振幅比为 0.75 ± 1.25，最低能隙未分辨。',size=10,color=muted)
    save(fig,'bias')
    data={k:[r for r in map(json.loads,(base/'ensembles.jsonl').read_text(encoding='utf-8-sig').splitlines())
        if r['N']==12 and r['family']=='stage' and r['ch']==k and r['arm'] in ('main','init_zeros')] for k in labels}
    fig=plt.figure(figsize=(11.8,7.6))
    fig.text(.045,.936,'N = 12    有效能隙随虚时间的变化',weight='bold',size=18)
    fig.text(.96,.94,'g = 1    /    合并 768 链',color=muted,size=11,ha='right')
    vals=[]
    for i,ch in enumerate(labels):
        ax=fig.add_axes([.085+.485*(i%2),.555-.361*(i//2),.385,.26])
        rows=data[ch];r=table['pooled',ch]
        X=sum(np.sum(a['bins'],axis=0) for a in rows)
        V=sum(np.array(a['M2'])*a['n']/(a['n']-1) for a in rows)
        t=np.array(rows[0]['t'])
        # Actual choices below use overlapping .12 secants, transparently marked.
        D=(np.eye(len(t))[:-3]-np.eye(len(t))[3:])/.12
        z=D@np.log(X)
        se=np.sqrt(np.diag(D@(V/np.outer(X,X))@D.T))
        u=(t[:-3]+t[3:])/2
        E,ratio,gap=(float(r[k]) for k in ['gls','ratio','gap'])
        pred=D@(-E*t+np.log1p(ratio*np.exp(-gap*t)))
        for ctr,x,e,p in zip(u,z,se,pred):vals.append([ch,ctr,x,e,p,E,float(r['ED'])])
        ax.axhline(float(r['ED']),ls=(0,(5,3)),lw=1.3,c=ink,label='同尺寸 ED')
        ax.axhline(E,ls=(0,(1.3,1.7)),lw=1.8,c=orange,label='双指数外推的最低隙')
        ax.plot(u[1:],pred[1:],color=green,lw=2,label='双指数对有限时间的预测')
        ax.plot(u[:2],pred[:2],ls=':',color=green,lw=1.6)
        ax.errorbar(u,z,yerr=se,fmt='o',ms=4.3,elinewidth=1.1,color=blue,mfc='white',capsize=2,label='实测有效能隙')
        ax.set_xlim(0,1.)
        ax.set_xticks(np.arange(6)*.2)
        ax.grid(axis='both',color=grid,lw=.7)
        ax.tick_params(length=0,pad=5)
        ax.set_title(labels[ch]+('    最低隙不稳定' if ch=='dJ' else ''),loc='left',size=14,pad=6)
        if i>=2:ax.set_xlabel(r'虚时间中点  $\tau$',labelpad=3)
        if i==0:fig.legend(ncol=4,frameon=False,loc='center',bbox_to_anchor=(.51,.88),fontsize=10)
    fig.text(.043,.074,r'点为相隔 0.12 的对数比除以 0.12，误差线为整链协方差线性传播的 ±1 SE。相邻点重叠，各图纵轴量程不同。',size=10,color=muted)
    fig.text(.043,.032,r'拟合使用 0.04–1.00 的全部相邻时间差。最左侧点包含零时刻，绿线用点线标示该段外推。水平线只标中心值。',size=10,color=muted)
    save(fig,'effective')
    with (base/'effective.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(['ch','mid_time','effective','se','predicted_effective','E_gls','ED']);w.writerows(vals)
meta['effective.csv']=sha('effective.csv')
(base/'figure_meta.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
