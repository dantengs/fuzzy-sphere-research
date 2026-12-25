"""Display measured sizes only, and test sensitivity to illustrative powers."""
from ground import D, save
import csv, numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
def load(name):
    with (D/name).open() as f:return list(csv.DictReader(f))
ed=load('ED.csv')
pairs=load('crossings.csv')
two=[r for r in pairs if r['field']=='R' and int(r['M'])==int(r['N'])+2]
out=[]
for start in [5,6,7,8]:
    for p in [.5,1,1.5]:
        x,y=np.array([[(int(r['M'])+int(r['N']))/2,float(r['pchip'])] for r in two if int(r['N'])>=start]).T
        slope,offset=np.polyfit(x**(-p),y,1)
        out.append(dict(min_lower_N=start,p=p,intercept=offset,slope=slope))
save('sensitivity.csv',out)
mpl.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10,'axes.titleweight':'bold','pdf.fonttype':42})
fig,(a,b)=plt.subplots(1,2,figsize=(10.6,4.45),gridspec_kw={'width_ratios':[1.43,1]})
fig.subplots_adjust(left=.08,right=.98,top=.82,bottom=.23,wspace=.29)
fig.text(.025,.93,'SO(5) correlation ratio from saved ED ground states',fontsize=15,weight='bold')
for n,col,mark in [(5,'#7552A5','D'),(6,'#ab4b08','^'),(8,'#3c8071','s'),(10,'#2476b2','o'),(12,'#182633','v')]:
    points=sorted((float(r['g']),float(r['R'])) for r in ed if int(r['N'])==n and float(r['g'])<=1.1)
    a.plot(*zip(*points),color=col,marker=mark,markersize=3.7,lw=1.25,label=str(n))
a.set(xlabel=r'$g=V/U$',ylabel=r'$1-S_1/S_0$',xlim=(.08,1.1),ylim=(.65,.863))
a.legend(title='N',ncol=1,loc='upper right',frameon=False,fontsize=8)
a.set_title('a    Selected sizes',loc='left')
for dn,col,marker in [(1,'#066894','o'),(2,'#ab4b08','s')]:
    group=[r for r in pairs if r['field']=='R' and int(r['M'])==int(r['N'])+dn]
    x=np.array([(int(r['N'])+int(r['M']))/2 for r in group])
    y=np.array([float(r['pchip']) for r in group])
    b.vlines(x,[float(r['lo']) for r in group],[float(r['hi']) for r in group],color=col,alpha=.45)
    b.scatter(x,y,marker=marker,c=col,s=23,label='N, N + '+str(dn))
b.set(ylabel='Crossing coupling',xlabel='Mean orbital count',ylim=(.15,1.0),xticks=[6,7,8,9,10,11])
b.set_title('b    Drift of pairwise crossings',loc='left')
b.legend(loc='upper left',bbox_to_anchor=(0,.84),frameon=False,fontsize=9)
for ax in (a,b):ax.grid(axis='y',alpha=.25)
qmc=8*.175/(1+3*.175)
a.axvline(qmc,color='#67646a',ls='--',lw=1)
b.axhline(qmc,color='#67646a',ls='--',lw=1)
b.text(5.55,.862,'Sphere QMC reference   0.918',fontsize=9)
fig.text(.04,.084,'Lines in a connect saved points. In b, markers show shape-preserving interpolation and bars show sampled brackets.',fontsize=9)
fig.text(.04,.04,'Dashed lines mark the spherical QMC crossing from Liao et al., arXiv:2605.03700, Fig. S4. No extrapolation is shown.',fontsize=9)
for ext,dpi in [('pdf',200),('png',170)]:fig.savefig(D/('crossings.'+ext),dpi=dpi)
fig.savefig(D/'preview.png',dpi=88)
