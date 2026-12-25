"""Reproduce the figure from the three derived tables written by audit.py."""
import csv, json
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
def read(s):
    with (D/s).open() as f:return list(csv.DictReader(f))
f=read('fixed.csv')
m=read('matched.csv')
r=read('responses.csv')
ns=list(range(5,13))
mpl.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'axes.titleweight':'bold','xtick.labelsize':9,'ytick.labelsize':9,'axes.edgecolor':'#8d9ba4','axes.labelcolor':'#162937','text.color':'#162937','mathtext.fontset':'dejavusans'})
fig,axs=plt.subplots(2,2,figsize=(10.6,7.1))
fig.subplots_adjust(left=.095,right=.966,top=.842,bottom=.14,wspace=.27,hspace=.52)
c1,c2='#036798','#B34211'
fig.text(.045,.95,'SO(5) fuzzy sphere   /   Finite-size calibration checks',weight='bold',fontsize=16)
fig.text(.045,.905,r'Current-gap units     = 2(E_i-E_0)/(E_J-E_0)$     •     $ counts orbitals',fontsize=10)
for ax,tag in zip(axs.flat,'abcd'):
    ax.grid(axis='y',alpha=.26)
    ax.set_axisbelow(True)
    ax.set_xlabel('N')
    ax.set_xticks(ns)
    ax.text(-.15,1.07,tag,transform=ax.transAxes,fontsize=14,weight='bold')
def add(ax,rows,k,label,second=False):
    x=[int(v['N']) for v in rows]
    ax.plot(x,[float(v[k]) for v in rows],ls='--' if second else '-',marker='s' if second else 'o',color=c2 if second else c1,label=label,ms=5,lw=1.7)
for ax,k,title in zip(axs[0],['phi','S'],[r'Vector scalar  $Y_\phi$',r'Singlet scalar  $Y_S$']):
    add(ax,[v for v in f if float(v['g'])==1],k,r'Fixed $g=1$')
    add(ax,m,k,r'Matched $Y_T\simeq3$',True)
    ax.set_title(title,loc='left')
    ax.legend(frameon=False)
ax=axs[1,0]
ax.set_title('First-order scalar test',loc='left')
add(ax,m,'j_from_J',r'From $J$ tower')
add(ax,m,'j_from_T',r'From $T$ tower',True)
ax.set_ylabel(r'Implied current shift $j$')
ax.legend(frameon=False,loc='lower left')
ax=axs[1,1]
ax.set_title('Response at matched points',loc='left')
ax.set_xticks([6,8,10,12,14])
for rows,fmt,c,label in [(r[:3],'o',c1,'ED, secant'),(r[3:],'s',c2,'DMRG, slope')]:
    ax.plot([int(v['N']) for v in rows],[float(v['abs_ratio']) for v in rows],fmt,color=c,label=label,ms=6)
ax.set_ylabel(r'$|\partial_g Y_S / \partial_g Y_T|$')
ax.set_ylim(0,1.9)
ax.legend(frameon=False)
fig.text(.045,.047,'a–c   ED only. Lines connect measured sizes. In c, agreement is required by first-order scalar perturbations.',fontsize=9)
fig.text(.045,.02,'d   Both N = 14 estimates overlap. Their shared truncation uncertainty is unknown. No continuum fit is shown.',fontsize=9)
for ext in ['pdf','png']:fig.savefig(D/('checks.'+ext),dpi=210)
fig.savefig(D/'preview.png',dpi=99)
(D/'figure.json').write_text(json.dumps(dict(source=['fixed.csv','matched.csv','responses.csv'],size_inches=[10.6,7.1],dpi=210,matplotlib=mpl.__version__),indent=2))

