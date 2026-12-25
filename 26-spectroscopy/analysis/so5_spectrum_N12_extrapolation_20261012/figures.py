"""Scientific diagnostic figures from fixed CSV results. No fit is recomputed here."""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
BASE=Path(__file__).resolve().parent;OUT=BASE/'figures';OUT.mkdir(exist_ok=True)
def read(name):
    with (BASE/'results'/name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
points=read('spectrum_points.csv');fits=read('fit_variants.csv');comp=read('comparison_all.csv')
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':8,
 'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'svg.fonttype':'none','pdf.fonttype':42,'legend.frameon':False})
blue='#246788';grey='#727A82';amber='#B28132';purple='#835C91'
contract={'conclusion':'Adding N12 slightly shifts core linear intercepts while model-dependent continuum uncertainty persists.',
 'scope':'Diagnostic plots of running-coupling raw-spectrum sequence, not CFT-primary certification.',
 'panels':'Core finite-size fits and full-window model intercepts; fixed old-stable cohort and intercept shifts.',
 'backend':'Python/matplotlib','exports':'PNG 300dpi, editable SVG/PDF','uncertainty':'No statistical confidence bars; sensitivity envelopes in CSV.',
 'sources':['spectrum_points.csv','fit_variants.csv','comparison_all.csv','stable_old_width0p1.csv']}
(OUT/'figure_contract.json').write_text(json.dumps(contract,indent=2),encoding='utf-8')
keys=['C2=2|L=0|r=001','C2=5|L=0|r=001','C2=0|L=0|r=002'];names=[r'$\phi$',r'$T_{14}$',r'$S$']
def f(key,top,model):return next(r for r in fits if r['key']==key and int(r['top_n'])==top and r['model']==model and r['start_n']=='6' and not r['omitted_n'])
def evalf(row,x):return float(row['intercept'])+float(row['coef1'])*(np.sqrt(x) if row['model']=='sqrtN' else x)+(float(row['coef2'])*x*x if row['coef2'] else 0)
fig,axes=plt.subplots(2,3,figsize=(7.4,4.8),layout='constrained')
x=np.linspace(0,1/6,250)
for j,(key,name) in enumerate(zip(keys,names)):
    ax=axes[0,j];rs=sorted([r for r in points if r['key']==key],key=lambda r:int(r['n']))
    ax.axvspan(0,1/12,color='#EEF2F5',zorder=0)
    ax.plot(x,evalf(f(key,11,'linearN'),x),color=grey,ls='--',lw=1.1)
    for model,color,style in [('linearN',blue,'-'),('quadraticN',amber,':'),('sqrtN',purple,'-.')]:ax.plot(x,evalf(f(key,12,model),x),color=color,ls=style,lw=1.15)
    ax.scatter([1/int(r['n']) for r in rs[:-1]],[float(r['Delta']) for r in rs[:-1]],s=19,facecolors='white',edgecolors='#263442',zorder=4)
    ax.scatter([1/12],[float(rs[-1]['Delta'])],s=70,marker='*',color=blue,zorder=5)
    ax.set(xlim=(-.003,.176),xlabel=r'$1/N$',ylabel=r'$\Delta_N$',title=name+' finite-size fits')
    ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.text(.04,.92,chr(97+j),transform=ax.transAxes,fontweight='bold')
    ax2=axes[1,j]
    for k,model in enumerate(['linearN','quadraticN','sqrtN']):
        yold=float(f(key,11,model)['intercept']);ynew=float(f(key,12,model)['intercept'])
        ax2.plot([k-.08,k+.08],[yold,ynew],color='#B8BDC2',lw=1)
        ax2.scatter(k-.08,yold,marker='s',s=23,color=grey);ax2.scatter(k+.08,ynew,marker='o',s=23,color=blue)
    ax2.set(xticks=range(3),xticklabels=[r'$1/N$',r'$1/N+1/N^2$',r'$1/\sqrt{N}$'],ylabel=r'$\Delta_\infty$',title=name+' model intercepts')
    ax2.ticklabel_format(axis='y',style='plain',useOffset=False);ax2.text(.04,.92,chr(100+j),transform=ax2.transAxes,fontweight='bold')
handles=[Line2D([],[],marker='o',ls='',mfc='white',mec='#263442',label='N6–11 data'),Line2D([],[],marker='*',ls='',color=blue,label='N12 data'),
 Line2D([],[],ls='--',color=grey,label='N≤11 linear'),Line2D([],[],color=blue,label='N≤12 linear'),Line2D([],[],ls=':',color=amber,label='N≤12 quadratic'),Line2D([],[],ls='-.',color=purple,label='N≤12 sqrt')]
fig.legend(handles=handles,loc='outside upper center',ncol=3,fontsize=7.3)
for ext in ['png','svg','pdf']:fig.savefig(OUT/f'core_fits.{ext}',dpi=300,bbox_inches='tight')
plt.close(fig)

stable=read('stable_old_width0p1.csv')
fig,(ax,ax2)=plt.subplots(1,2,figsize=(7.4,3.8),layout='constrained',gridspec_kw={'width_ratios':[1.35,1]})
for i,r in enumerate(stable):
    old=float(r['inf_Nle11_linear']);new=float(r['inf_Nle12_linear']);ax.plot([old,new],[i,i],color='#B8BDC2',lw=1.2)
    ax.scatter(old,i,color=grey,marker='s',s=22);ax.scatter(new,i,color=blue,s=22)
labels=[r['key'].replace('|','  ').replace('r=00','r=') for r in stable]
ax.set(yticks=range(len(stable)),yticklabels=labels,xlabel=r'Linear $\Delta_\infty$',title='Fixed old-stable cohort (width ≤ 0.10)');ax.invert_yaxis()
ax2.axvline(0,color='#B8BDC2',lw=.8)
ax2.scatter([float(r['linear_intercept_shift']) for r in stable],range(len(stable)),s=24,color=blue)
ax2.set(yticks=range(len(stable)),yticklabels=[],xlabel=r'Added-N12 shift in $\Delta_\infty$',title='Same ten raw-spectrum observables');ax2.invert_yaxis()
fig.legend(handles=[Line2D([],[],color=grey,marker='s',ls='',label='N≤11'),Line2D([],[],color=blue,marker='o',ls='',label='N≤12')],loc='outside upper center',ncol=2)
for ext in ['png','svg','pdf']:fig.savefig(OUT/f'old_stable_comparison.{ext}',dpi=300,bbox_inches='tight')
plt.close(fig)
print('Saved six figure files in',OUT)
