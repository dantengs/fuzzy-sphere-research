"""Rebuild all vector plots from stored observations and fitted parameters."""
from pathlib import Path
import json, csv
import numpy as np
from scipy.linalg import expm
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.ticker import FixedLocator, FixedFormatter
from matplotlib.lines import Line2D
home=Path(__file__).resolve().parent
p=home/'reproduction'
def rows(file):
    with file.open(encoding='utf8') as fd: return list(csv.DictReader(fd))
fonts={f.name for f in fm.fontManager.ttflist}
cn=next((s for s in ['Microsoft YaHei','Noto Sans CJK SC','SimHei','Arial Unicode MS'] if s in fonts),'DejaVu Sans')
ink='#152F41'; blue='#04776F'; red='#C15B28'; gray='#73869A'; grid='#D9E3E7'; purple='#655791'
mpl.rcParams.update({'font.family':cn,'mathtext.fontset':'dejavusans','pdf.fonttype':42,
    'font.size':9,'axes.unicode_minus':False,'text.color':ink,'axes.labelcolor':ink,
    'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#9caebc','xtick.major.size':2.5,'ytick.major.size':2.5,'legend.frameon':False,
    'axes.titlepad':7,'legend.handlelength':2.2,'legend.fontsize':8.3,'axes.titlesize':10})
f=json.loads((p/'extra.json').read_bytes())
get=lambda k:f['25_9_free_'+k+'_0']
N,obs,sig=[np.array(get('R')[k]) for k in ['N','obs','sigma']]
r=1-(np.sin(3*np.pi/16)/np.sin(7*np.pi/16))**1.228
styles=[('R',blue,'-','R  固定实根'),('C',red,'--','C  持续慢流')]
def save(fig,name):
    fig.savefig(home/'figures'/(name+'.pdf'),bbox_inches='tight',pad_inches=.045,metadata={'CreationDate':None})
    plt.close(fig)
def basics(ax,title=None):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color=grid,lw=.55)
    if title: ax.set_title(title,loc='left',weight='bold')
def model(k,ns,x):
    g=get(k)
    a,b,c,v=(0.,.742,g['c'],r) if k=='R' else (-g['d'],0.,-g['curv'],g['v'])
    u=np.array(g['latent'][-1])-v
    z=np.stack([expm(.5*np.log(n/193)*np.array([[b/2,a],[-c,-b/2]]))@np.stack([u,np.ones_like(u)]) for n in ns])
    return v+z[:,0]/z[:,1]+np.array(g['amp'])*(25/ns[:,None])**(g['omega']/2),a+(x-v)*(b+c*(x-v))
nn=np.geomspace(25,193,181)
xx=np.linspace(.399,.555,401)
curves={k:model(k,nn,xx) for k in 'RC'}
for k in 'RC':np.testing.assert_allclose(model(k,N,xx)[0],get(k)['pred'],atol=1e-10)
def trace(ax,j,tiny=False):
    ax.errorbar(N,obs[:,j],yerr=sig[:,j],fmt='o',color=ink,ms=3.0 if tiny else 3.9,capsize=2,lw=1,zorder=5,label='图示数据')
    for k,col,ls,label in styles: ax.plot(nn,curves[k][0][:,j],ls=ls,lw=1.8,color=col,label=label)
    ax.set_xscale('log')
    ticks=N[[0,1,3,5]] if tiny else N
    ax.xaxis.set_major_locator(FixedLocator(ticks));ax.xaxis.set_major_formatter(FixedFormatter([str(int(i)) for i in ticks]))
    ax.minorticks_off()
fig,(a,b)=plt.subplots(1,2,figsize=(7.65,2.67))
fig.subplots_adjust(wspace=.33)
basics(a,'A   同一个裸角的有限尺寸观测')
trace(a,-1)
a.set(xlabel=r'轨道数 $N$（对数刻度）',ylabel='$q=1-Q$',ylim=(.502,.577))
basics(b,'B   扣除修正后的两条拟合流')
b.axhline(0,color=ink,lw=.85);b.axvline(r,ymin=.235,color=gray,ls=':',lw=1.2)
for k,col,ls,label in styles:b.plot(xx,curves[k][1],ls=ls,lw=2,color=col,label=label)
b.plot(r,0,'o',ms=4.5,color=blue)
b.annotate('$r=0.5024$',xy=(r,0),xytext=(.413,.017),arrowprops=dict(arrowstyle='->',color=gray,lw=.75))
b.set(xlim=(.399,.555),ylim=(-.11,.05),ylabel=r'$\beta(x)$',xlabel=r'流变量 $x$（局部放大）')
b.legend(loc='lower right',fontsize=8)
save(fig,'opening')
fig,axes=plt.subplots(2,4,figsize=(8,3.7))
fig.subplots_adjust(hspace=.63,wspace=.50)
for j,ax in enumerate(axes.flat):
    basics(ax,'角 '+str(j+9))
    trace(ax,j,True)
    ax.tick_params(labelsize=8)
    if j%4==0: ax.set_ylabel('$q$')
save(fig,'angles')
fig,(a,b)=plt.subplots(1,2,figsize=(7.7,2.52),gridspec_kw={'width_ratios':[1.15,1]})
fig.subplots_adjust(wspace=.30)
dif=np.genfromtxt(p/'eq5.csv',delimiter=',',names=True)
squares=np.genfromtxt(p/'eq6.csv',delimiter=',',names=True)
for j,ax in enumerate([a,b]):
    basics(ax,['A   六组尺寸差分与加权拟合','B   大尺寸的高角区'][j])
    ax.axhline(0,color=ink,lw=.85)
    for n,col,m in zip(np.unique(dif['n1']),['#A3ADB6','#7499AE','#3778A1',purple,red,blue],['v','d','^','x','+','o']):
        d=dif[dif['n1']==n]
        if j and n<49:continue
        ax.errorbar(d['m'],d['beta'],d['err'],color=col,fmt=m,ms=(4.3 if m in ['x','+'] else 3.0),elinewidth=.75,capsize=.9,alpha=.95,label=str(int(n))+'–'+str(int(d['n2'][0])))
    ax.errorbar(squares['fig_m'],squares['fig_beta'],squares['fig_hw'],fmt='s',color=ink,ms=3.0,elinewidth=.9,capsize=1.5,label='式（6）')
    ax.set_xlabel('端点均值 $m$')
a.set_ylabel('有限尺寸流速')
fig.legend(*a.get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.52,-.096),ncol=7,columnspacing=.7,handletextpad=.12,fontsize=8.2)
b.set(xlim=(.399,.56),ylim=(-.116,.064))
save(fig,'flow')
fig,(a,b)=plt.subplots(1,2,figsize=(7.75,2.51));fig.subplots_adjust(wspace=.31)
basics(a,'A   固定修正指数，重拟合其余参数')
basics(b,'B   两个生成模型的经验累积分布')
prof=rows(p/'checked_profile.csv');draws=rows(p/'calibration.csv')
T=json.loads((p/'calibration.json').read_bytes())['observed']
for k,col,ls,label in styles:
    x,y=zip(*sorted((float(d['omega']),float(d['delta'])) for d in prof if d['key']=='25_9_free_'+k+'_0'))
    a.plot(x,y,color=col,lw=1.7,ls=ls,label=label,marker='.',markersize=3.1)
    a.plot(get(k)['omega'],0,'o',color=col,ms=4)
    vals=np.sort([float(d['T']) for d in draws if d['gen']==k])
    b.step(vals,np.arange(1,len(vals)+1)/len(vals),where='post',lw=1.7,ls=ls,color=col,label=k+' 生成')
a.axhline(3.84,color=gray,ls=':',lw=1.3)
a.set(xlim=(0,6.1),ylim=(-.65,12),xlabel=r'$\omega$',ylabel=r'$\Delta\chi^2$')
a.legend(loc='upper right')
b.axvline(T,color=ink,ls=':',lw=1.3)
b.set(xlim=(-6,18),ylim=(-.04,1.04),xlabel=r'$T=\chi_R^2-\chi_C^2$',ylabel='累积比例')
b.legend(loc='lower right')
save(fig,'calibration')
fig,(a,b)=plt.subplots(1,2,figsize=(7.6,2.23));fig.subplots_adjust(wspace=.32)
basics(a,'A   逐角预测偏差');basics(b,'B   每个角对分差的贡献')
s=np.genfromtxt(p/'projection.csv',delimiter=',',names=True)
for ax in (a,b): ax.axhline(0,color=ink,lw=.7);ax.set_xticks(s['idx']);ax.set_xlabel('裸角序号')
for j,(k,col,ls,label) in enumerate(styles):
    a.plot(s['idx']+(-.075 if j==0 else .075),s['z_'+k],['o','^'][j],ms=5,color=col,label=k)
a.set(ylim=(-3.1,3.6),ylabel='标准化偏差 $z$')
a.legend(loc='lower right',ncol=2,handletextpad=.1,columnspacing=.4)
delta=s['z_R']**2-s['z_C']**2
b.bar(s['idx'],delta,width=.57,color=[red if v>0 else blue for v in delta])
b.set_ylabel('$z_R^2-z_C^2$')
save(fig,'hold')
fig,(a,b)=plt.subplots(1,2,figsize=(7.65,2.67));fig.subplots_adjust(wspace=.29)
ed=rows(home/'table6'/'fits.csv')
n,g,d=np.loadtxt(home/'table6'/'table6.csv',delimiter=',',skiprows=1).T
for ax,minN,title in [(a,5,'A   使用全部八个尺寸'),(b,9,'B   只用最后四个尺寸')]:
    basics(ax,title)
    ax.axhline(3,color=gray,lw=1,ls=':')
    ax.axvspan(1/np.sqrt(12),1/np.sqrt(minN),facecolor='#E7EFF3',lw=0)
    for m,c,ls,lab in [('sqrt_quadratic',purple,'-','二次于 $N^{-1/2}$'),('inverse_quadratic',blue,'--','二次于 $N^{-1}$'),('free_power',red,'-.','自由幂')]:
        v=next(x for x in ed if int(x['Nmin'])==minN and x['model']==m)
        power,D,A,B=map(float,[v[i] for i in ['p','D','a','b']])
        x=np.linspace(0,minN**(-.5),301)
        w=(minN*x*x)**power
        ax.plot(x,D+A*w+B*w**2,color=c,lw=1.7,ls=ls,label=lab)
        ax.plot(0,D,'o',ms=3.7,color=c)
    t=n>=minN
    ax.plot(n[t]**(-.5),d[t],'o',color=ink,ms=3.4)
    ax.set_xlabel(r'$N^{-1/2}$')
    ax.set_ylim(2.7,3.24)
    ax.set_yticks(np.arange(2.7,3.25,.1))
a.set_ylabel(r'$\Delta_s^{\rm eff}$');a.legend(loc='upper left',fontsize=8)
save(fig,'singlet')

