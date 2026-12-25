"""Display only locked q data and predictions. No fit choices are changed."""
import json
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter
from scipy.linalg import expm

here=Path(__file__).absolute().parent
src=here/'evolution_fixed'
raw=np.loadtxt(src/'input.csv',delimiter=',',skiprows=1).reshape(8,16,4)[2:,:,:]
fits={g['group']:g['fits']['general'] for g in json.loads((src/'results.json').read_bytes())}
data=1-raw[:,:,2]
sigma=raw[:,:,3]
N=raw[:,0,0]
assert list(N)==[25,49,69,97,137,193]
night='#172f45'
blue='#006fac'
orange='#b74b14'
mpl.rcParams.update({'font.family':'Microsoft YaHei','text.color':night,'axes.labelcolor':night,
    'xtick.color':night,'ytick.color':night,'axes.unicode_minus':False,'font.size':10,
    'mathtext.fontset':'dejavusans','pdf.fonttype':42,'axes.spines.right':False,
    'axes.spines.top':False,'axes.edgecolor':'#90a1ae','xtick.direction':'out','ytick.direction':'out'})
fig,(left,right)=plt.subplots(1,2,figsize=(11.7,5.1))
fig.subplots_adjust(top=.742,bottom=.245,left=.078,right=.977,wspace=.25)
fig.text(.04,.92,'最大裸角处，扣除有限尺寸修正后的流向取决于拟合窗口',fontsize=16,weight='bold')
fig.text(.04,.845,r'图 2(a) 的比值  $q=1-Q$，轨道数 $N=25$ 至 $193$。两种拟合均使用自由二次流，每个裸角都有独立修正振幅。',fontsize=10.5)
for ax in (left,right):
    ax.set_axisbelow(True)
    ax.grid(axis='y',lw=.6,color='#dce4ea')
    ax.tick_params(labelsize=9)
for g,offset,color,tag,style in [('N25_all_free',0,blue,'全角拟合','-'),('N25_high_free',8,orange,'高角拟合','--')]:
    f=fits[g]
    a,b,c=f['abc']
    latent=np.array(f['latent'])
    amp=f['amplitude'][-1]
    u=latent[-1,-1]
    def qfit(sizes):
        M=np.array([[b/2,a],[-c,-b/2]])
        z=np.stack([expm(t*M)@np.array([u-.5,1]) for t in .5*np.log(sizes/N[-1])])
        return z[:,0]/z[:,1]+.5+amp*(N[0]/sizes)**(f['omega']/2)
    assert np.max(abs(qfit(N)-np.array(f['pred'])[:,-1]))<1e-10
    xx=np.geomspace(25,193,180)
    left.plot(xx,qfit(xx),color=color,ls=style,lw=2,label=tag)
    right.plot(np.arange(1+offset,17),latent[-1]-latent[0],color=color,ls=style,
               lw=1.6,marker='s' if offset==0 else '^',markersize=4,label=tag+'的流变量')
left.errorbar(N,data[:,-1],yerr=sigma[:,-1],fmt='o',color=night,ms=4,capsize=3,lw=1.3,label='论文图示值',zorder=5)
right.errorbar(np.arange(1,17),data[-1]-data[0],yerr=np.hypot(sigma[-1],sigma[0]),fmt='o',
               color=night,ms=4,capsize=2,lw=1,label='观测量',zorder=5)
left.set_title(r'A   最大裸角 $\theta/\pi=255/512$ 下的观测量',loc='left',fontsize=11.5,pad=11)
right.set_title('B   从 25 到 193 个轨道的变化量',loc='left',fontsize=11.5,pad=11)
left.set_xscale('log')
left.xaxis.set_major_locator(FixedLocator(N))
left.xaxis.set_major_formatter(FixedFormatter([str(int(i)) for i in N]))
left.minorticks_off()
left.set_xlabel('轨道数  $N$（对数刻度）')
left.set_ylabel('$q$')
left.set_ylim(.503,.58)
right.axhline(0,c='#617780',lw=1,zorder=0)
right.set_xticks(np.arange(1,17))
right.set_ylim(-.165,.052)
right.set_ylabel(r'末值 $-$ 初值')
right.set_xlabel('裸角序号（从小到大）')
for ax in (left,right):
    ax.legend(loc='lower left',bbox_to_anchor=(0,-.332),ncol=3,fontsize=9,frameon=False,
              columnspacing=1.1,handlelength=1.8,handletextpad=.5,borderaxespad=0)
fig.text(.04,.021,'黑点误差按图示半宽独立传播。右图彩线是扣除各模型修正后推断的变化量，不能直接观测。高角拟合只使用第 9 至 16 个角。',fontsize=9,color='#39566a')
fig.savefig(here/'flow_comparison.png',dpi=165)
fig.savefig(here/'flow_comparison.pdf')
