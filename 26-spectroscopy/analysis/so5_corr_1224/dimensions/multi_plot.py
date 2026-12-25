"""General research figure. All curves use tabulated old spectra or saved fits."""
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import font_manager
import matplotlib.pyplot as plt
import numpy as np
from analyze import OUT,table,G


def render():
    dest=OUT/'multi'
    rows=table(dest/'comparison.csv')
    ret=table(dest/'retuned.csv')
    fits={r['case']:r for r in table(dest/'fits.csv')}
    cn=next(f for f in ('Microsoft YaHei','Noto Sans CJK SC','SimHei') if f in font_manager.get_font_names())
    ink,sub,blue,orange,green='#142E42','#405A6E','#006899','#B24815','#006850'
    mpl.rcParams.update({'font.family':[cn,'DejaVu Sans'],'pdf.fonttype':42,
                        'font.size':11,'text.color':ink,'axes.labelcolor':ink,
                        'axes.spines.top':False,'axes.spines.right':False,
                        'axes.spines.left':False,'axes.edgecolor':'#B5C4CD',
                        'xtick.color':sub,'ytick.color':sub})
    fig,(a,b,c)=plt.subplots(1,3,figsize=(14,5.75))
    fig.subplots_adjust(left=.06,right=.982,bottom=.264,top=.723,wspace=.302)
    fig.text(.022,.906,'加入自旋 2 和 4 后，一级后裔更接近能谱，临界耦合仍不稳定',fontsize=18.3,weight='bold')
    fig.text(.023,.825,r'球面 SO(5) 模型   /   左、中图取 $g=0.9,1.0$ 附近的拟合，右图用 $0.7$ 至 $1.5$ 的扫描数据检验重新定标',fontsize=11.1,color=sub)
    for ax in (a,b,c):
        ax.tick_params(length=0,pad=5,labelsize=10)
        ax.grid(axis='y',color='#D9E2E9',lw=.8)
        ax.set_axisbelow(True)
    a.set_title('留出一个尺寸的均方根误差',loc='left',pad=12,fontsize=13)
    for off,col,edge,lbl,keys in [
            (-.18,blue,blue,'$N=11$',['predict11_scalar','predict11_spin2','predict11_spin4','predict11']),
            (.18,'white',orange,'$N=12$',['scalar','spin2','spin4','combined'])]:
        a.bar(np.arange(4)+off,[float(fits[k]['test_rms']) for k in keys],.32,
              color=col,edgecolor=edge,lw=1.6,label=lbl)
    a.set(xticks=np.arange(4),xticklabels=[r"$s,s'$",r"$+T'$",r"$+C_4$",r"$+T',C_4$"],
          ylim=(0,.078),yticks=[0,.02,.04,.06],xlabel=r"在 $s,s'$ 上加入的算符")
    a.legend(loc='upper right',frameon=False,fontsize=10)
    b.set_title(r'未参与拟合的 $\phi$ 后裔间距差',loc='left',pad=12,fontsize=13)
    n=np.arange(7,13)
    q=[r for r in rows if r['case']=='combined' and float(r['g'])==1 and r['field']=='Zphi']
    assert all(r['used']=='False' for r in q) and np.array_equal([int(r['N']) for r in q],n)
    b.axhline(0,color=sub,lw=.8)
    for field,color,m,ls,label in [('data',blue,'o','-','原能谱'),('fit',orange,'s','--','四算符预测')]:
        b.plot(n,[float(r[field]) for r in q],marker=m,ls=ls,lw=2,color=color,
               ms=6,mfc='white' if field=='fit' else color,mew=1.5,label=label)
    b.set(xticks=n,ylim=(-.263,.042),yticks=[-.25,-.2,-.15,-.1,-.05,0],
          xlabel=r'轨道数 $N$   ·   $g=1.0$')
    b.legend(loc='center left',bbox_to_anchor=(.02,.626),frameon=False,fontsize=10)
    c.set_title(r'修正 $Y_T$ 后重新求得的 $g(N)$',loc='left',pad=12,fontsize=13)
    for case,key,color,mark,ls,label in [
            ('broad','g_star',blue,'o','-',r'原定标'),
            ('broad','g_retuned',orange,'s','--',r'加入自旋项'),
            ('broad_Z','g_retuned',green,'^','-.',r'再拟合 $\phi$ 二级后裔')]:
        s=[r for r in ret if r['case']==case]
        assert np.array_equal(n,[int(r['N']) for r in s])
        c.plot(n,[float(r[key]) for r in s],ls=ls,marker=mark,lw=2,color=color,
               ms=6,mew=1.5,mfc=color if mark=='o' else 'white',label=label)
    c.axhline(G,color=sub,ls=':',lw=1.6,label=r'QMC 参考值')
    c.set(xticks=n,ylim=(.825,1.644),yticks=[.9,1.,1.1,1.2,1.3,1.4],xlabel=r'轨道数 $N$')
    c.legend(loc='upper left',ncol=2,frameon=False,fontsize=9.2,columnspacing=.8,handlelength=1.7,handletextpad=.48)
    fig.text(.023,.119,r'左图包括三个标量、应力张量和一级后裔。留出尺寸仍使用该尺寸的矩阵元，$N=12$ 缺少的 $C_4$ 矩阵元沿用 $N=11$ 的值。',color=sub,fontsize=10.3)
    fig.text(.023,.052,r'中图为 $Z_\phi=Y_{(P^2\phi)_2}-2Y_{P\phi}+Y_\phi$。右图扣除拟合的无关算符项后在原能谱上插值求根，曲线连接有限尺寸的点，不代表热力学极限。',color=sub,fontsize=10.3)
    for name,dpi in [('checks.pdf',300),('checks.png',300),('preview.png',106)]:
        fig.savefig(dest/name,dpi=dpi,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    render()
