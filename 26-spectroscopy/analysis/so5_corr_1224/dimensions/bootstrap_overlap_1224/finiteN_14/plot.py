"""Render the archived step and divided differences. No new spectrum."""
from pathlib import Path
import csv,json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FormatStrFormatter
d=Path(__file__).resolve().parent
def read(k):
 with (d/(k+'.csv')).open() as f:return list(csv.DictReader(f))
u=next(r for r in read('decomposition') if r['method']=='cubic' and r['run']=='fine14')
b=next(r for r in read('shape') if r['method']=='g_path' and r['offset']=='0')
cn=next(f for f in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if f in font_manager.get_font_names())
ink,sub,blue,red,green='#102E46','#425A70','#006497','#AD3C10','#006950'
mpl.rcParams.update({'font.family':[cn,'DejaVu Sans'],'font.size':11,'pdf.fonttype':42,
'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,
'axes.spines.left':False,'axes.edgecolor':'#B5C4CD','xtick.color':sub,'ytick.color':sub})
fig,ax=plt.subplots(1,2,figsize=(11.5,5.6),gridspec_kw={'width_ratios':[1.26,1]})
fig.subplots_adjust(left=.076,right=.975,bottom=.248,top=.733,wspace=.265)
fig.text(.027,.909,r'调高耦合抵消了约 81% 的单态下降',fontsize=18,weight='bold')
fig.text(.029,.836,r'以守恒流为能量单位，$Y_s=2(E_s-E_0)/(E_J-E_0)$。 两个尺寸在同一耦合下的差值为 $-0.02413$。',fontsize=11.7,color=sub)
for a in ax:
 a.grid(axis='y',color='#D7E1E9',lw=.8);a.set_axisbelow(True);a.tick_params(length=0,pad=5,labelsize=10.2)
a=ax[0];a.set_title(r'A   从 $N=12$ 到 $N=14$ 的两步变化',loc='left',fontsize=12.5,pad=12,weight='bold')
v=[float(next(r['S_path'] for r in read('paths') if r['N']=='12')),float(u['S12']),float(u['S14'])]
a.set_ylim(2.805,2.843);a.set_xlim(-.40,2.40)
a.set_yticks([2.810,2.820,2.830,2.840]);a.yaxis.set_major_formatter(FormatStrFormatter('%.3f'))
a.set_xticks([0,1,2],['N = 12  ·  ED\ng = 1.00924','N = 12  ·  内插\ng = 1.08175','N = 14  ·  DMRG\ng = 1.08175'])
for i,c in enumerate([red,blue]):
 a.annotate('',xy=(i+1,v[i+1]),xytext=(i,v[i]),arrowprops=dict(arrowstyle='-|>',color=c,shrinkA=6,shrinkB=6,lw=2,mutation_scale=14))
for i,m in enumerate(['o','o','D']):
 a.plot(i,v[i],m,ms=8,markeredgewidth=1.6,mfc='white' if i==1 else ink,mec=ink)
 a.text(i,v[i]+(.00185 if i==1 else -.00225),f'{v[i]:.5f}',ha='center',va='bottom' if i==1 else 'top',fontsize=10.7,weight='bold')
a.text(.06,2.8333,'调高耦合\n+0.01959',ha='center',va='center',color=red,fontsize=11.2)
a.text(1.96,2.8313,'固定耦合增大尺寸\n−0.02413',ha='center',va='center',color=blue,fontsize=11.2)
a.text(.93,2.8092,'合计  −0.00454',ha='center',va='center',fontsize=10.4,weight='bold')
a=ax[1];a.set_title(r'B   谱匹配耦合的漂移在加快',loc='left',pad=12,fontsize=12.5,weight='bold')
y=[float(b[k]) for k in ['slope_8_10','slope_10_12','slope_12_14']]
a.bar(range(3),y,color=[blue,blue,green],width=.56)
a.set_ylabel(r'$\Delta g_T\,/\,\Delta\ln N$',fontsize=12);a.set_ylim(0,.56)
a.set_xticks(range(3),['8 → 10','10 → 12','12 → 14']);a.set_xlabel('轨道数 N',fontsize=10.5)
for i,z in enumerate(y):a.text(i,z+.014,f'{z:.3f}',ha='center',fontsize=11,weight='bold')
fig.text(.028,.086,'A   空心点来自 ED 网格的三次样条内插。先换耦合再换尺寸，箭头表示两次比较。',color=sub,fontsize=10)
fig.text(.028,.032,r'B   取 $Y_T\approx3$ 的已有耦合点。若 $g_T=g_c-A N^{-p}$ 且 $A,p>0$，柱高应逐段下降。',color=sub,fontsize=10)
for name,dpi in [('preview.png',133),('shift.png',300),('shift.pdf',300)]:fig.savefig(d/name,dpi=dpi,facecolor='white')
(d/'figure.json').write_text(json.dumps(dict(matplotlib=mpl.__version__,font=cn,inches=list(fig.get_size_inches()),dpi=[133,300],tables=['decomposition.csv','shape.csv','paths.csv']),indent=2))
