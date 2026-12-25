"""External reference comparison only after all fits have been frozen."""
from freeze import hashes
from project import OUT,read,sha,write,keys
import csv,json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

assert read(OUT/'fits.sha256.json')==hashes(),'Fit bundle changed'
p=read(OUT/'project.json')
b=read(OUT/'scalar.json')
m=read(OUT/'matrix_results.json')
s=read(OUT/'stress.json')
r=read(OUT/'rotation.json')
moms=read(OUT/'moment_fit.json')
lag=read(OUT/'lag_results.json')
source=OUT.parents[1]/'results/so5_ed_audit_20261212/ed.json'
ref=read(source)['values']
rows=[]
def add(method,window,est,status,scheme):
    ed=ref[n][k]
    e,err=est.get('value'),est.get('se')
    z=(e-ed)/err if e is not None and err else None
    rows.append([n,k,method,window,e,err,ed,z,status,scheme])
for n in ('8','12'):
    for k in keys:
        a,l=(.24,.60) if n=='8' else (.28,.72)
        for method,item in p[n][k].items():
            for window,params in [('primary',(a,l)),('later',(a+.2,l+.2))]:
                status='pairwise nonflat' if item['flat']['over'] else 'pairwise passed'
                add(method,'%.2f-%.2f'%params,item[window],status if window=='primary' else 'window check','chain JK train+validation')
        for variant,d in b[n][k].items():
            for win,start in [('full',.04),('shift',.12)]:
                q=d[win]
                add('scalar2_'+variant,f'from {start:.2f}',q['energy'],','.join(q['flags']) or 'no local warning','group JK train+validation')
        for x in m['results']:
            if x['size']!=int(n) or x['channel']!=k:continue
            for idx in ('1','3'):
                out=s[n][k][idx][str(x['K'])]
                flags=x['flags'].copy()
                if out['train_refit_warnings']:flags.append('training JK')
                energy=out['energy'].copy()
                if not out['convergence']:energy['se']=None
                add('matrix'+str(x['K']),f'from {int(idx)*.04:.2f}',energy,','.join(flags) or 'no local warning','group JK train+validation')
        for x in moms['results']:
            if x['N']!=int(n) or x['key']!=k:continue
            for z in x['fits']:
                if z['cap']!=25 or z['floor']!=0:continue
                bad=[]
                if np.any(z['jk_limits']) or np.any(z['limits']):bad.append('boundary')
                if z['gaussian_linear']['tail']<.01:bad.append('residual')
                if z['jk_failed']:bad.append('failure')
                if z['fraction'][0]<.01 or z['E_se'][0]>.25*z['E'][0]:bad.append('weak')
                add('moment'+str(z['k']),f"from {x['tmin']:.2f}",dict(value=z['E'][0],se=z['E_se'][0]),','.join(bad) or 'check changed window','conditional group JK')
        for lkey in ('shift_0.08','shift_0.04'):
            item=lag[lkey][f'{n}_{k}']['main']
            add('lag_'+lkey,'%.2f-%.2f'%(a,l),item.get('lag') or {},item['lag_status']['status'],'chain JK train+validation')
with (OUT/'all_methods.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.writer(f)
    w.writerow(['N','channel','method','window','E0','SE','ED','z_vs_ED','diagnostic','uncertainty'])
    w.writerows(rows)
print(len(rows),'rows')
with mpl.rc_context({'font.sans-serif':['Microsoft YaHei','DejaVu Sans'],'axes.unicode_minus':False,
        'font.size':11,'text.color':'#19324a','axes.labelcolor':'#19324a','axes.spines.top':False,
        'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'path'}):
    fig,(a,x)=plt.subplots(1,2,figsize=(12.1,5.9),gridspec_kw={'width_ratios':[1,1.08]})
    fig.subplots_adjust(left=.073,right=.976,bottom=.235,top=.75,wspace=.46)
    fig.text(.04,.918,'变分投影的统计代价与多态拟合的窗口稳定性',fontsize=17,weight='bold')
    fig.text(.04,.855,'g = 1    /    Δτ = 0.04    /    N=8 用 128 条训练链与 256 条验证链，N=12 用 256 条训练链与 512 条验证链',fontsize=10.5)
    blue='#076A9B'; orange='#AA4607'
    a.set_title(r'$\partial J$    原窗能隙标准误相对原算符的倍数',fontsize=12,loc='left',pad=13)
    x.set_title(r'$T$    N=12 的最低能隙估计',fontsize=12,loc='left',pad=13)
    a.grid(axis='y',color='#DDE4E8',lw=.7);a.set_axisbelow(True)
    ll=['raw','cap1.25','cap1.50','cap2.00','gevp']
    for n,color,mark,ofs in [('8',blue,'o',-.11),('12',orange,'D',.11)]:
        v=[p[n]['dJ'][k]['se_factor'] for k in ll]
        pos=np.arange(len(v))+ofs
        a.vlines(pos,0,v,color=color,lw=1.6,alpha=.75)
        a.plot(pos,v,marker=mark,color=color,ls='none',label='N='+n,ms=6)
        for j in [2,4]:
            a.annotate(f'{v[j]:.2f}',(pos[j],v[j]),xytext=((-9 if ofs<0 else 9),9),textcoords='offset points',ha='center',color=color,fontsize=10)
    a.set_xticks(range(len(ll)),['原算符','1.25','1.50','2.00','完整投影'])
    a.set_ylim(0,8.5);a.set_xlim(-.4,4.5);a.set_xlabel('训练误差上限（倍）',labelpad=8)
    a.legend(loc='upper left',frameon=False)
    a.axhline(1,color='#63768A',ls=':',lw=1)
    x.axvline(ref['12']['tensor_T'],color='#647184',lw=1.2,ls='--')
    x.text(ref['12']['tensor_T']+.001,3.42,'ED',fontsize=10,color='#4a5568')
    x.set_yticks([3,2,1,0],['矩阵二态','矩阵三态','原算符双态','投影后双态'])
    x.set_ylim(-.93,3.7);x.grid(axis='x',color='#DDE4E8',lw=.7);x.set_axisbelow(True)
    for j,(st,win,t,color,mk) in enumerate([('1','full',.04,blue,'o'),('3','shift',.12,orange,'D')]):
        vals=[s['12']['tensor_T'][st][q]['energy'] for q in ('2','3')]+[b['12']['tensor_T'][q][win]['energy'] for q in ('raw','limited')]
        for i,v in enumerate(vals):
            x.errorbar(v['value'],3-i+.11-j*.22,xerr=v['se'],color=color,fmt=mk,capsize=3,
                       mfc='white' if i==0 else color,ms=6,lw=1.5,label=f'起点 {t:.2f}' if i==1 else None)
    x.set_xlabel('绝对能隙估计（误差棒为 ±1 SE）',labelpad=8)
    x.legend(loc='lower right',ncol=2,frameon=False,fontsize=9.5)
    x.set_xlim(2.235,2.355)
    for ax in (a,x):
        ax.spines['bottom'].set_color('#b1bdc9');ax.spines['left'].set_color('#b1bdc9')
    fig.text(.04,.09,'左图采用整链删样。右图训练集与验证集各做 32 组删样，包含重估训练权重的波动。空心点表示矩阵二态残差检验失配。',fontsize=10)
    fig.text(.04,.041,'同一批数据的结果相关。虚线是拟合完成后加入的精确对角化参照，误差未涵盖有限投影、时间步长和态数截断。',fontsize=10)
    for ext in ('png','pdf'):
        fig.savefig(OUT/f'comparison.{ext}',dpi=150,facecolor='white')
    plt.close(fig)
with Image.open(OUT/'comparison.png') as im:
    write(OUT/'figure_meta.json',dict(mpl=mpl.__version__,size=im.size,dpi=im.info.get('dpi'),mode=im.mode,
        sha256={f.name:sha(f) for f in (source,OUT/'fits.sha256.json',OUT/'all_methods.csv',OUT/'comparison.png',OUT/'comparison.pdf')}))
