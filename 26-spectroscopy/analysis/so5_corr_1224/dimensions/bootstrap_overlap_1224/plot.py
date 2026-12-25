"""Projection plots from overlap.py tables. No hulls and no generated physics data."""
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager
from matplotlib.patches import Rectangle,Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
ink,sub,grid='#122E43','#425C6C','#dce6ea'
blue,orange,teal,red,plum='#075E9A','#B55413','#087662','#A23143','#6D438C'
cn=next(a for a in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if a in font_manager.get_font_names())
mpl.rcParams.update({'font.family':[cn,'DejaVu Sans'],'axes.unicode_minus':False,'font.size':10,'pdf.fonttype':42,'text.color':ink,'axes.labelcolor':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#BDD1DB','xtick.color':sub,'ytick.color':sub,'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlepad':10,'axes.titlesize':12,'legend.frameon':False})
def box(ax,k):
 for x,y,w,h,face,edge,ls in [(.51,2.50 if k=='s' else 1.27,.09,.22 if k=='s' else .20,'#e1f0fb','#78a6c0','-'),(.54,2.54 if k=='s' else 1.35,.03,.14 if k=='s' else .07,'#cee4f4',blue,'--')]:
  ax.add_patch(Rectangle((x,y),w,h,facecolor=face,edgecolor=edge,lw=1,ls=ls,zorder=-3))
def style(ax):
 ax.grid(axis='y',color=grid,lw=.65,zorder=-1);ax.set_axisbelow(True);ax.tick_params(length=0,pad=5)
def save(fig,name):
 for ext,dpi in [('png',192),('pdf',230)]:fig.savefig(name+'.'+ext,dpi=dpi,facecolor='white')
 fig.savefig('preview.png' if name=='summary' else name+'_preview.png',dpi=106 if name=='summary' else 79,facecolor='white')
 plt.close(fig)
def points(color,marker,label,sz=7):
 return Line2D([],[],marker=marker,ls='',color=color,label=label,ms=sz)
p=pd.read_csv('classified.csv.gz',low_memory=False)
mix=pd.read_csv('mixed_candidates.csv').iloc[:4];ed=pd.read_csv('ed_joint.csv')
fin=pd.read_csv('finite.csv').query("mode=='Pphi' and N>=10")
slope=pd.read_csv('secants.csv');ope=pd.read_csv('ope.csv')
lo,hi=fin.rt.min(),fin.rt.max()
fig,ax=plt.subplots(2,2,figsize=(12.5,9.3))
fig.subplots_adjust(left=.073,right=.976,top=.807,bottom=.135,wspace=.20,hspace=.48)
fig.text(.036,.943,'SO(5)    |    现有 ED 三维拟合与 Bootstrap 约束',fontsize=18,weight='bold')
fig.text(.037,.900,r'上排为单矢量 $\Lambda=27$ 的两项必要条件。两图使用相同的 124 组拟合，色框表示 ED 宽、窄参考范围。',fontsize=10.8,color=sub)
fig.legend(handles=[points(teal,'o','数值可行',5),points(red,'x','数值排除',6),points(blue,'.','ED 条件截距',9),points(orange,'D','混合场候选',6),points(plum,'+','ED 后裔定标，N = 10–12',8)],ncol=5,loc='upper left',bbox_to_anchor=(.033,.89),handletextpad=.3,columnspacing=2.0)
for j,k in enumerate(['s','t']):
 a=ax[0,j];style(a);box(a,k)
 z=p[p.tag==k+'2']
 for code,col,marker in [('primal',teal,'o'),('dual',red,'x')]:
  q=z[z.status==code];a.scatter(q.phi,q[k],s=13 if marker=='o' else 18,c=col,marker=marker,alpha=.72,linewidths=.95 if marker=='x' else 0)
 a.scatter(ed.phi,ed[k],color=blue,s=10,lw=0,zorder=3)
 a.scatter(mix.phi,mix[k],marker='D',s=46,c=orange,lw=.7,edgecolors='white',zorder=5)
 a.scatter(fin.phi,fin[k],marker='+',s=65,c=plum,lw=1.6,zorder=4)
 a.set(xlim=(.504,.646),ylim=(1.6,2.81) if j==0 else (1.11,1.578),xlabel=r'$\Delta_\phi$',ylabel=r'$\Delta_s$' if j==0 else r'$\Delta_t$')
 a.set_title(['A    单态标量','B    内部对称无迹张量'][j])
 if j==1:
  u=np.array([.51,.60]);a.fill_between(u,u*lo,u*hi,color=plum,alpha=.15);a.plot(u,2.49*u,color=plum,lw=1.6,ls='--')
  a.text(.513,1.496,r'虚线为 $\Delta_t=2.49\,\Delta_\phi$',color=plum,fontsize=10)
 else:a.text(.513,2.295,r'宽框下沿为 $\Delta_s=2.50$',fontsize=10,color=blue)
a=ax[1,0];style(a)
a.set_title('C    假定临界耦合后，截距比值能否达到 2.49')
a.axhspan(lo,hi,facecolor='#e7ddee');a.axhline(2.49,ls='--',lw=1,c=plum)
for (window,model),u in ed.groupby(['window','model']):
 k=window=='global'
 a.plot(u.gc,u.rt,color=teal if k else blue,ls='-' if model=='free' else '--',marker='.',ms=3,lw=1.6,label=('九点' if k else '四点')+('，自由幂' if model=='free' else r'，$p=1$'))
a.text(.898,2.496,'N = 10–12 实测带',color=plum,va='center',fontsize=9)
a.legend(loc='lower right',ncol=2,columnspacing=1,fontsize=9)
a.set(xlabel=r'假定的 $g_c=V/U$',ylabel=r'$\Delta_t/\Delta_\phi$',ylim=(2.393,2.507),xlim=(.892,1.208))
a=ax[1,1];style(a);a.set_title('D    能隙比的响应方向与一阶微扰预测')
a.axhline(0,color=sub,lw=.8);a.axhspan(mix.D.min(),mix.D.max(),facecolor='#f9e4cb')
a.text(5.04,.023,'混合场四个候选的预测范围',color='#8C420E',va='center',fontsize=9.5)
for color,(g,q) in zip([blue,teal,plum],slope.groupby('g1')):
 a.plot(q.N,q.D,'o-',color=color,ms=4,lw=1.3,label='%.1f–%.1f'%(g,g+.1))
a.scatter(ope.N,ope.D,c=ink,marker='x',s=44,label='原调参点 OPE',zorder=5)
a.set(xlabel=r'轨道数 $N$',ylabel=r'$\delta(D_t/D_\phi)\,/\,\delta(D_s/D_\phi)$',ylim=(-.084,.035),xlim=(4.8,12.2))
a.legend(loc='lower left',ncol=2,fontsize=9,columnspacing=1)
fig.text(.034,.051,'A、B 仅显示局部投影。红叉仅对同一外场维数及更高的相应谱下界有排除意义。完整三维采样另列。',fontsize=10,color=sub)
fig.text(.034,.022,'C 的四条线连接已有拟合网格。D 的彩色点为相邻耦合割线，叉号为同一单态插入给出的局部导数比。',fontsize=10,color=sub)
save(fig,'summary')
fig,axs=plt.subplots(2,2,figsize=(12,8.7))
fig.subplots_adjust(left=.084,right=.974,top=.84,bottom=.135,wspace=.245,hspace=.47)
fig.text(.033,.935,'SO(5)    |    区分沿调参轨迹的稳定性与固定耦合的稳定性',fontsize=17,weight='bold')
fig.text(.034,.89,r'原调参点 $g_*(N)$ 由 $2D_T/D_J=3$ 定义。OPE 比值共用分母 $\lambda_{\phi\phi t}$。',color=sub,fontsize=11)
for a in axs.flat:style(a)
a=axs[0,0];a.set_title('A    同一能隙比，两条路径')
for g,q in pd.read_csv('../gc_band_09_12/observations.csv').groupby('g'):
 a.plot(q.N,q.t_over_phi,'o-',ms=3.7,lw=1.4,color={.9:teal,1.:blue,1.1:plum,1.2:orange}[g],label='g = %.1f'%g)
a.plot(ope.N,ope.rt,'x--',ms=6,lw=1.4,c=ink,label=r'$g_*(N)$')
a.axhline(2.49,c=sub,ls=':',lw=1)
a.legend(ncol=2,loc='upper right',fontsize=9);a.set(xlabel='N',ylabel=r'$D_t/D_\phi$',ylim=(2.483,2.518))
a=axs[0,1];a.set_title('B    逐尺寸反演与原调参点')
q=pd.read_csv('ratio_roots.csv')
a.plot(ope.N,ope.gstar,'o-',color=ink,ms=4,label=r'原 $g_*(N)$')
a.plot(q.N,q.g_linear,'D--',color=red,ms=5,label=r'$D_t/D_\phi=2.49$')
a.legend(loc='upper left',fontsize=9)
a.text(5.1,.923,'N = 5–9 在区间内无括根',color=red,fontsize=9)
a.set(xlabel='N',ylabel='g',ylim=(.847,1.028))
a=axs[1,0];a.set_title('C    原调参点相对混合场 Λ = 23 的偏差')
for k,name,col in [('phiphis',r'$\phi\phi s$',blue),('ttt',r'$ttt$',teal),('stt',r'$stt$',orange),('alt_phiphis',r'$\phi\phi s$ 另一插入',plum)]:
 a.plot(ope.N,100*(ope[k]/mix.iloc[3][k.replace('alt_','')]-1),ls='--' if k.startswith('alt') else '-',marker='o',ms=4,lw=1.55,c=col,label=name)
a.axhline(0,c=sub,lw=.8);a.set(xlabel='N',ylabel='相对偏差  (%)',ylim=(-53,7));a.legend(ncol=2,loc='center left',bbox_to_anchor=(0,.36),fontsize=9,handlelength=1.5)
a=axs[1,1];a.set_title('D    响应比的尺寸交叉随定标移动')
cr=pd.read_csv('crossings.csv')
for k,col,lab in [('J',blue,'守恒流'),('Pphi',teal,'矢量后裔间距'),('T',orange,'应力张量')]:
 h=cr[(cr.scale==k)&(cr.method=='spline')&(cr.N>=8)&(cr.M==cr.N+1)]
 a.plot(h.N,pd.to_numeric(h.roots),marker='o',ms=5,c=col,label=lab)
a.set(xticks=[8,9,10,11],xticklabels=['8, 9','9, 10','10, 11','11, 12'],xlabel='相邻尺寸对',ylabel='交叉耦合',ylim=(.78,1.0));a.legend(loc='upper left',fontsize=9)
fig.text(.035,.054,r'B 只在实测 $g=0.9$ 至 1.2 内线性插值。C 采用原文系数归一化，偏差未赋予统计权重。',color=sub)
fig.text(.035,.024,r'D 取 $\partial_g Y_t/\partial_g Y_\phi$，$Y$ 是各能标下的有效维数。交叉搜索延伸到 $g=0.8$，图中空白表示未见变号。',color=sub)
save(fig,'ope_paths')
fig,axs=plt.subplots(5,2,figsize=(11.4,14.8),sharex=True)
fig.subplots_adjust(top=.903,bottom=.082,left=.117,right=.963,wspace=.18,hspace=.18)
fig.text(.034,.952,'三维原始记录的完整投影    |    单矢量 Bootstrap',fontsize=17,weight='bold')
fig.legend(handles=[points(teal,'o','数值可行',5),points('#bb7d80','o','数值排除',5),points(blue,'o','ED 条件截距',5),points(orange,'D','混合场四候选',6)],ncol=4,loc='upper left',bbox_to_anchor=(.025,.938),handletextpad=.2)
for i,(tag,lab) in enumerate(zip(['base','33','44','27G','43G'],['Λ27   无额外隙','Λ27   (3, 3)','Λ27   (4, 4)','Λ27   旧扫描','Λ43   旧扫描'])):
 y=p[p.tag==tag]
 for j,k in enumerate(('s','t')):
  a=axs[i,j];style(a);box(a,k)
  for st,c1 in [('dual','#bc7477'),('primal',teal)]:
   q=y[y.status==st]
   a.scatter(q.phi,q[k],s=2.6,alpha=.54,c=c1,linewidths=0,rasterized=True)
  a.scatter(ed.phi,ed[k],s=5,c=blue,lw=0);a.scatter(mix.phi,mix[k],s=21,c=orange,marker='D',edgecolor='white',lw=.4)
  a.set(xlim=(.48,1.22),ylim=(.39,3.1),ylabel=r'$\Delta_s$' if not j else r'$\Delta_t$')
  if j==0:a.text(-.18,.5,lab,transform=a.transAxes,rotation=90,ha='center',va='center',weight='bold')
  else:a.plot([.51,.6],[2.49*.51,2.49*.60],ls='--',lw=1,c=plum)
  if i==4:a.set_xlabel(r'$\Delta_\phi$')
fig.text(.036,.029,'每组分别展示全部已分类记录，未拟合曲面。投影会重合，部分历史扫描共享数据，不可累加成独立样本。',color=sub)
save(fig,'all_scans')

