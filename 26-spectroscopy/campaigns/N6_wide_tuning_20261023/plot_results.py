"""Python plot of the computed N6 wide coupling scan and fine-root residual."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
d=json.loads((OUT/'wide_scan.json').read_text(encoding='utf-8'))
r=d['roots'][0];old=d['reference'];g0=d['old_g']
points=sorted(d['samples'],key=lambda x:x['g'])
fine=sorted(d['near_root_samples'],key=lambda x:x['g'])
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                     'font.size':9,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,
                     'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,
                     'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white'})
fig,axes=plt.subplots(1,2,figsize=(7.2,3.6),gridspec_kw={'width_ratios':[1.15,1]})
fig.subplots_adjust(left=.10,right=.98,bottom=.27,top=.79,wspace=.35)
ax=axes[0]
ax.plot([p['g'] for p in points],[p['F'] for p in points],color='#0072B2',lw=1.3)
ax.scatter([p['g'] for p in points[::5]],[p['F'] for p in points[::5]],color='#0072B2',s=8,zorder=3)
ax.axhline(0,color='#777777',lw=.8)
ax.axvline(r['g'],color='#D55E00',ls=(0,(3,2)),lw=.9)
ax.scatter([r['g']],[0],marker='*',s=85,color='#D55E00',zorder=5)
ax.annotate(r'$g_*\simeq0.861432395$',xy=(r['g'],0),xytext=(3.2,.45),
            arrowprops={'arrowstyle':'->','color':'#555555','lw':.8},fontsize=8.5)
ax.set_xlim(0,10);ax.set_xlabel(r'$g=V/U$');ax.set_ylabel(r'$F(g)=\Delta_{\rm stress}-3$')
ax.set_title('Wide scan: 0–10',fontsize=10,pad=8)
ax.grid(axis='y',color='#E7E7E7',lw=.45)

ax=axes[1]
ax.axhspan(-10,10,color='#EFEFEF',zorder=0)
ax.axhline(0,color='#777777',lw=.8,zorder=1)
ax.plot([1e6*(p['g']-g0) for p in fine],[1e6*p['F'] for p in fine],color='#0072B2',lw=1.4)
ax.scatter([0],[1e6*old['F']],marker='o',s=35,facecolors='white',edgecolors='#D55E00',lw=1.2,zorder=5,label='Previous coupling')
ax.scatter([1e6*(r['g']-g0)],[1e6*r['F']],marker='*',s=85,color='#009E73',zorder=6,label='Refined zero')
ax.set_xlim(-50,50);ax.set_xticks([-50,-25,0,25,50]);ax.set_xlabel(r'$10^6(g-g_{\rm old})$');ax.set_ylabel(r'$10^6 F(g)$')
ax.set_title('Fine scan near the zero',fontsize=10,pad=8)
ax.legend(loc='upper right',fontsize=7.5,handlelength=1)
for ax,label in zip(axes,['a','b']):
    ax.text(-.20,1.12,label,transform=ax.transAxes,fontsize=11,fontweight='bold',va='top')
fig.suptitle('N = 6: production-Hamiltonian coupling scan',fontsize=11,y=.98)
fig.text(.10,.145,'One zero in [0, 10]; all adaptive intervals resolved with matrix-norm / spectral-gap checks.',fontsize=7.5,color='#444444')
fig.text(.10,.095,r'Grey band: previous numerical tolerance $|F|\leq10^{-5}$. Points are computed spectra.',fontsize=7.5,color='#444444')
fig.text(.10,.045,'Scope: specified finite-size anchors in exported SO(5) sectors; this is not a criticality certificate.',fontsize=7.5,color='#444444')
fig.canvas.draw();renderer=fig.canvas.get_renderer();w,h=fig.canvas.get_width_height()
outside=[]
for t in fig.findobj(matplotlib.text.Text):
    if not t.get_visible() or not t.get_text():continue
    b=t.get_window_extent(renderer)
    if b.x0<-2 or b.y0<-2 or b.x1>w+2 or b.y1>h+2:outside.append(t.get_text())
if outside:raise RuntimeError('Text outside canvas: '+repr(outside))
stem=OUT/'N6_wide_coupling_scan'
for ext in ['pdf','svg']:fig.savefig(stem.with_suffix('.'+ext),bbox_inches='tight')
fig.savefig(stem.with_suffix('.png'),dpi=450,bbox_inches='tight')
plt.close(fig)
print(stem)
