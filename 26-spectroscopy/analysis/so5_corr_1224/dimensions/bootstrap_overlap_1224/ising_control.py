"""Dimensionless ratios only, reusing the published Fig. 8/10 data reconstruction."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib,json
d=Path(__file__).resolve().parent
q=d.parents[2]/'ising_cpt_public'
files={}
def take(k):
 f=q/(k+'.csv')
 files[str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
 return pd.read_csv(f)
s,e=.518148806,1.41262528
v=take('spectrum')
assert len(v)==16
f=take('fig10')
m=take('fig8_paths')
def compare(v):
 x=v[['N','h']].copy()
 x['method']=np.where(v.N<=17,'ED','MPS')
 for nm,A,r in [('sigma',3*v.s/v['T'],s),('epsilon',3*v.e/v['T'],e),('ratio',v.e/v.s,e/s),('desc_gap',3*(v.s1-v.s)/v['T'],1.),('sigma2_split',3*(v.s22-v.s20)/v['T'],0.)]:
  x[nm]=A;x[nm+'_minus_CB']=A-r
  if r:x[nm+'_pct']=100*(A/r-1)
 # solve minimal-CPT scaling from the two known levels only
 C=e*(e-3)
 M=np.array([[s,1],[s+1,1+C/(6*s)]])
 scale,coupling=np.linalg.solve(M,v[['s','s1']].values.T)
 x['minimal_T_before_subtraction']=v['T']/scale
 x['minimal_sigma_before_subtraction']=v.s/scale
 x['minimal_epsilon_before_subtraction']=v.e/scale
 x['minimal_sigma_shift']=coupling/scale
 return x
z=compare(v);w=compare(f)
for nm,ref in [('sigma',.52428857),('epsilon',1.41355766)]:
 assert abs(z[z.N==16][nm].iloc[0]-ref)<1e-8
 assert abs(z[z.N==17][nm].iloc[0]-w.iloc[-1][nm])<1e-7
base=take('baseline')
b=base[(base.Nmin==8)&(base.p==1)].iloc[0]
a=z[z.N>=8]
intercept=np.polyfit(1/a.N,a[['sigma','epsilon']].values,1)[1]
np.testing.assert_allclose(intercept,[b.sigma,b.epsilon],atol=2e-12,rtol=0)
fit=take('summary').query("name=='anchor_E6'").iloc[0]
for row in (intercept,[fit.sigma,fit.epsilon]):
 print(row,(np.array(row)/[s,e]-1)*100)
print('reference ratio',e/s)
print(z[z.N.isin([6,8,12,16,17,20,24,32])].round(7).to_string(index=False))
print(w[['N','h','sigma','epsilon','ratio','ratio_pct','minimal_T_before_subtraction']].to_string(index=False))
print('split16',z[z.N==16].sigma2_split.iloc[0])
for y,file in [(z,'ising_unsubtracted.csv'),(w,'ising_field.csv')]:
 y.to_csv(d/file,index=False,encoding='utf-8-sig')
for file in [q/'extract.py',q/'assess.py',q/'ED_3DIsing_SciPost_final.tex',*sorted((q/'Figs').glob('3DIsingCFT_L_scaling*.pdf'))]:
 files[str(file)]=hashlib.sha256(file.read_bytes()).hexdigest()
(d/'ising_sources.json').write_text(json.dumps(files,ensure_ascii=False,indent=2),encoding='utf-8')

import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager
from matplotlib.lines import Line2D
cn=next(a for a in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if a in font_manager.get_font_names())
ink,sub,blue,teal,red='#122E43','#425C6C','#075E9A','#087662','#A23143'
mpl.rcParams.update({'font.family':[cn,'DejaVu Sans'],'axes.unicode_minus':False,'font.size':10.5,'pdf.fonttype':42,'text.color':ink,'axes.labelcolor':ink,
'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#BDD1DB','xtick.color':sub,'ytick.color':sub,'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlepad':11,'axes.titlesize':12,'legend.frameon':False})
fig,axs=plt.subplots(1,2,figsize=(11.5,5.05),gridspec_kw={'width_ratios':[1.35,1]})
fig.subplots_adjust(left=.082,right=.972,bottom=.228,top=.71,wspace=.20)
fig.text(.035,.895,'3D Ising    |    仅作能量定标后，与 Bootstrap 相差多少',fontsize=17,weight='bold')
for j,(ax,tab,key) in enumerate(zip(axs,[z,w],['N','h'])):
 ax.grid(axis='y',color='#dce6ea',lw=.65);ax.axhline(0,c=sub,lw=.85)
 ax.tick_params(length=0,pad=5)
 for k,col,label in [('sigma',blue,r'$3D_\sigma/D_T$'),('epsilon',teal,r'$3D_\epsilon/D_T$'),('ratio',red,r'$D_\epsilon/D_\sigma$')]:
  ax.plot(tab[key],tab[k+'_pct'],lw=1.65,c=col,label=label,ls='--' if k=='ratio' else '-')
  for name,marker in [('ED','o'),('MPS','p')]:
   h=tab[tab.method==name];ax.scatter(h[key],h[k+'_pct'],c=col,marker=marker,s=27 if marker=='o' else 55,edgecolors='white',lw=.55,zorder=3)
 ax.set_title([r'A    固定横场 $h=3.16$',r'B    固定尺寸 $N=17$'][j])
 if j:
  ax.set(xticks=w.h,xlabel='横场 h',ylim=(-1.98,1.48))
  ax.axvline(3.14,ls=':',lw=.9,c=sub)
  ax.annotate('比值仅偏低 0.046%',(3.14,-.04553),(3.143,.57),ha='left',color=red,fontsize=9.5,arrowprops={'color':red,'arrowstyle':'->'})
 else:
  ax.set(xticks=[6,8,12,16,20,24,28,32],xlabel='尺寸 N',ylim=(-2.89,1.53),ylabel='相对 Bootstrap 的偏差  (%)')
handles,labels=axs[0].get_legend_handles_labels()
fig.legend(handles=handles+[Line2D([],[],color=ink,ls='',marker='o',label='ED'),Line2D([],[],color=ink,ls='',marker='p',ms=8,label='MPS')],ncol=5,loc='upper left',bbox_to_anchor=(.028,.866),columnspacing=2.3)
fig.text(.036,.055,r'由 Läuchli 等人图 8 和图 10 的数值曲线恢复。$V_0=4.75$，未扣除微扰。零线对应每个量各自的 Bootstrap 参考值。',color=sub,fontsize=9.7)
for ext,dpi in [('pdf',200),('png',120)]:fig.savefig(d/('ising_control.'+ext),dpi=dpi)
plt.close(fig)

