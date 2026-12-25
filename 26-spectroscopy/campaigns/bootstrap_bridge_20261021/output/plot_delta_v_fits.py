"""Plot the supplied SO(5) vector dimensions and free-four-parameter fits.

Run with Python, NumPy, SciPy and Matplotlib. Outputs are written beside this
script. Values retain the precision of the existing spectrum tables.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT=Path(__file__).resolve().parent
N=np.arange(5.,13.)
DELTA=np.array([0.5932029960819807,0.5863970441957015,
                0.5834175116395576,0.5827767708182602,
                0.5835534851011519,0.5852195871959974,
                0.5874055128471024,0.5899109669921212])

# A stable basis spans 1, 1/N, N^-p even near p=0 or p=1.
def design(n,p):
    x=8/np.asarray(n);l=np.log(x)
    if abs(p)<1e-7:z=x-1-l
    elif abs(p-1)<1e-7:z=x*l-x+1
    else:z=(np.expm1(p*l)-p*(x-1))/(p*(p-1))
    return np.column_stack([np.ones(len(x)),x,z])

def profile(n,y,p):
    X=design(n,p);scales=np.linalg.norm(X,axis=0)
    beta=np.linalg.lstsq(X/scales,y,rcond=None)[0]/scales
    return float(np.sum((X@beta-y)**2)),beta

fits=[]
for start in [5,6,7,8]:
    mask=N>=start;n=N[mask];y=DELTA[mask]
    grid=np.linspace(-20,20,8001)
    scores=np.array([profile(n,y,p)[0] for p in grid]);j=int(np.argmin(scores))
    opt=minimize_scalar(lambda p:profile(n,y,p)[0],
                        bounds=(grid[max(0,j-2)],grid[min(len(grid)-1,j+2)]),
                        method='bounded',options={'xatol':1e-12})
    p=float(opt.x);sse,beta=profile(n,y,p)
    a=float(beta[0]+beta[2]/p)
    b=float(8*(beta[1]-beta[2]/(p-1)))
    c=float(8**p*beta[2]/(p*(p-1)))
    fits.append(dict(start=start,a=a,b=b,c=c,p=p,stable_beta=beta,
                     RMSE=float(np.sqrt(sse/len(n))),dof=len(n)-4))

plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],
                     'font.size':9,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,
                     'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,
                     'savefig.facecolor':'white','figure.facecolor':'white','axes.facecolor':'white'})
colors=['#0072B2','#D55E00','#009E73','#8B5BA6']
markers=['o','s','^','D']
fig=plt.figure(figsize=(7.2,5.55))
gs=fig.add_gridspec(2,1,height_ratios=[3.2,1.25],hspace=.10,
                    left=.13,right=.975,bottom=.17,top=.81)
ax=fig.add_subplot(gs[0]);res=fig.add_subplot(gs[1],sharex=ax)
handles=[Line2D([],[],ls='none',marker='o',ms=5,color='black',label='Spectrum data')]
for row,color,marker in zip(fits,colors,markers):
    start=row['start'];beta=row['stable_beta'];p=row['p']
    fitted_grid=np.linspace(start,12,400)
    ax.plot(fitted_grid,design(fitted_grid,p)@beta,color=color,lw=1.5,zorder=2)
    if start>5:
        excluded_grid=np.linspace(5,start,180)
        ax.plot(excluded_grid,design(excluded_grid,p)@beta,color=color,lw=1.1,ls=(0,(3,2)),alpha=.8,zorder=1)
    mask=N>=start
    residual=1e5*(DELTA[mask]-design(N[mask],p)@beta)
    res.plot(N[mask],residual,color=color,lw=.95,marker=marker,ms=4,
             markerfacecolor='white',markeredgewidth=1,zorder=3)
    handles.append(Line2D([],[],color=color,lw=1.5,marker=marker,ms=3.5,
                           markerfacecolor='white',label=f'$N={start}$–12; $p={p:.3f}$'))

ax.scatter(N,DELTA,s=30,facecolors='white',edgecolors='black',linewidths=1.1,zorder=5)
ax.set_ylabel(r'$\Delta_v$')
ax.set_xlim(4.8,12.2)
ax.set_xticks(N.astype(int));ax.tick_params(labelbottom=False)
ax.grid(axis='y',lw=.45,color='#E6E6E6')
res.axhline(0,color='#777777',lw=.8,zorder=1)
res.set_xlabel(r'$N$')
res.set_ylabel(r'Residual $(\times10^{-5})$',fontsize=9)
res.grid(axis='y',lw=.4,color='#ECECEC')
for axis,label in [(ax,'a'),(res,'b')]:
    axis.text(-.105,1.025,label,transform=axis.transAxes,fontsize=11,fontweight='bold',va='top')
fig.suptitle(r'$\Delta_v(N)=a+b/N+c/N^p$  (all four parameters free)',fontsize=11,y=.985)
fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.54,.94),
           ncol=3,fontsize=8.3,handlelength=2.2,columnspacing=1.5,labelspacing=.7)
fig.text(.13,.078,'Solid lines: fitted sizes. Dashed lines: extension to excluded sizes.',fontsize=8,color='#444444')
fig.text(.13,.047,'Residual = data − fit. Equal weights; no statistical error bars supplied.',fontsize=8,color='#444444')
fig.canvas.draw()

# Check text is inside the canvas before exporting all formats from Matplotlib.
renderer=fig.canvas.get_renderer();width,height=fig.canvas.get_width_height()
outside=[]
for text in fig.findobj(matplotlib.text.Text):
    if not text.get_visible() or not text.get_text():continue
    box=text.get_window_extent(renderer)
    if box.x0 < -2 or box.y0 < -2 or box.x1 > width+2 or box.y1 > height+2:
        outside.append(text.get_text())
if outside:raise RuntimeError('Text outside canvas: '+repr(outside))
stem=OUT/'Delta_v_N5_N12_four_parameter_fits'
for ext in ['pdf','svg']:
    fig.savefig(stem.with_suffix('.'+ext),bbox_inches='tight')
fig.savefig(stem.with_suffix('.png'),dpi=400,bbox_inches='tight')
plt.close(fig)
payload=dict(data=[dict(N=int(n),Delta_v=float(d)) for n,d in zip(N,DELTA)],
             fits=[{k:v for k,v in r.items() if k!='stable_beta'} for r in fits],
             figure_contract=dict(conclusion='Finite-window fits follow the data closely, while their exponents vary strongly across fit windows.',
                                  archetype='quantitative_grid_with_hero_and_residual_panel',backend='Python_matplotlib',
                                  data_points=8,fit_windows=['5-12','6-12','7-12','8-12'],
                                  error_bars='none supplied',intervals='none shown',
                                  N9_to_12_excluded='four points/four parameters, zero residual degrees of freedom',
                                  extrapolation='only back-extension within observed N range; no infinite-N limit plotted'),
             QA=dict(all_text_inside_canvas=True,editable_svg_text=True,pdf_fonttype=42,
                     export_formats=['PNG400dpi','PDF','SVG']))
(OUT/'Delta_v_N5_N12_four_parameter_fits_data.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'exports':[str(stem.with_suffix('.'+ext)) for ext in ['png','pdf','svg']],
                  'fit_parameters':payload['fits'],'QA':payload['QA']},ensure_ascii=False,indent=2))
