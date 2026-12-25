"""Post hoc sensitivity checks. No replacement for the frozen fits in paired.json."""
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.linalg import eigh
from scipy.stats import chi2
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
D=OUT.parent/'var_scale_20261212'
read=lambda p:json.loads(p.read_text(encoding='utf8'))
P=read(D/'paired.json')
R={}

def factors(x):
    return np.sqrt(1-1/len(x))*(x-x.mean(axis=0))

def ratios(x,w):
    # Central row then one deletion per whole chain.
    def dels(a):return np.concatenate([a.sum(0,keepdims=True),a.sum(0)-a])
    return dels(x)/dels(w)[:,None,None,None]

def mode(c):
    h=(c+c.conj().swapaxes(-1,-2))/2
    return eigh(h[6],h[2])[1][:,1]

def channels(z,key):
    train=z["id"]%3==0
    x=z[key].sum(axis=1)
    w=z["weight"].sum(axis=1)
    a=ratios(x[train],w[train])
    b=ratios(x[~train],w[~train])
    v=np.array([mode(c) for c in a])
    return a,b,v

def dj(z,n):
    a,b,v=channels(z,'dJ')
    alpha=-v[:,1]/v[:,0]
    assert max(abs(alpha.imag))<1e-10
    alpha=alpha.real
    g=P[str(n)]['channels']['dJ']
    lo,hi=[round(t/.04) for t in P[str(n)]['window']]
    u=np.arange(lo,hi+1)*.04
    u-=u.mean()
    def fit(c):
        y=c[:,lo:hi+1]
        assert np.all(y>0)
        return -np.log(y)@u/(u@u)
    def parts(c,x):
        return np.stack(np.broadcast_arrays(c[...,0,0],-x*(c[...,1,0]+c[...,0,1]),x*x*c[...,1,1]),-1).real
    def se(x):
        return np.linalg.norm(factors(x[1:]),axis=0)
    out=dict(alpha=alpha[0],alpha_se=se(alpha),sensitivity=[])
    for s in np.linspace(0,1,21):
        test=fit(parts(b,s*alpha[0]).sum(axis=2))
        train=fit(parts(b[0],s*alpha[:,None]).sum(axis=2))
        st,sv=se(train),se(test)
        out['sensitivity'].append(dict(s=s,value=test[0],train_se=st,validation_se=sv,se=np.hypot(st,sv)))
    for i,name in ((0,'baseline'),(-1,'optimized')):
        est=g['ols']['original'][name]
        for k in ('value','se'):
            np.testing.assert_allclose(out['sensitivity'][i][k],est[k],atol=1e-10,rtol=1e-10)
    p=parts(b,alpha[0])
    out['terms_relative_to_C00']=(p[0]/p[0,:,0,None]).tolist()
    out['times']=(np.arange(p.shape[1])*.04).tolist()
    out['signal_ratio']=np.divide(p[0].sum(axis=1),p[0,:,0]).tolist()
    out['fixed_direction_noise_ratio']=(se(p.sum(axis=2))/se(p[:,:,0])).tolist()
    out['fixed_direction_snr']=(p[0].sum(axis=1)/se(p.sum(axis=2))).tolist()
    out['baseline_snr']=(p[0,:,0]/se(p[:,:,0])).tolist()
    out['train_variance_share']=(st/np.hypot(st,sv))**2
    met=g['native']['training']['metric_eigenvalues']
    out['scaled_condition']=met[1]/met[0]
    out['ols_se_factor']=out['sensitivity'][-1]['se']/out['sensitivity'][0]['se']
    print(n,alpha[0],out['alpha_se'],out['terms_relative_to_C00'][10],out['train_variance_share'],out['sensitivity'][10])
    return out

def tensor(z):
    a,b,v=channels(z,'tensor_T')
    n=len(a)-1
    V=np.concatenate([v,np.repeat(v[:1],len(b)-1,axis=0)])
    C=np.concatenate([np.repeat(b[:1],n+1,axis=0),b[1:]])
    def fac(x):return np.concatenate([factors(x[1:n+1]),factors(x[n+1:])])
    opt=np.einsum('ki,ktij,kj->kt',V.conj(),C,V).real
    result={}
    for name,y in [('baseline',C[:,:,0,0].real),('optimized',opt)]:
        m=-np.diff(np.log(y[:,7:20]),axis=1)/.04
        f=fac(m)
        cov=f.T@f
        sig=np.sqrt(cov.diagonal())
        orig=P['12']['channels']['tensor_T']['native'][name]
        np.testing.assert_allclose(m[0],orig['effective'],rtol=1e-10)
        np.testing.assert_allclose(sig,orig['effective_se'],rtol=1e-10)
        r=dict(starts=(np.arange(7,19)*.04).tolist(),values=m[0].tolist(),se=sig.tolist(),cov=cov.tolist(),pairs=[])
        for i,j in zip(*np.triu_indices(12,1)):
            diff=m[0,i]-m[0,j]
            se=np.linalg.norm(f[:,i]-f[:,j])
            r['pairs'].append(dict(i=int(i),j=int(j),diff=diff,se=se,z=diff/se,rho=cov[i,j]/sig[i]/sig[j]))
        r['pairs'].sort(key=lambda d:-abs(d['z']))
        for k in (11,12):
            H=np.diff(np.eye(k),axis=0)
            d=H@m[0,:k]
            stat=d@np.linalg.solve(H@cov[:k,:k]@H.T,d)
            r[f'wald_{k}']=dict(stat=stat,df=k-1,p=chi2.sf(stat,k-1))
        result[name]=r
        print(name,r['pairs'][:2],r['wald_11'],r['wald_12'])
    return result

def plot():
    with mpl.rc_context({'font.sans-serif':['Microsoft YaHei','DejaVu Sans'],'axes.unicode_minus':False,
        'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,
        'text.color':'#172F46','axes.labelcolor':'#172F46','pdf.fonttype':42}):
        fig,(a,b)=plt.subplots(1,2,figsize=(11.5,5.3))
        fig.subplots_adjust(left=.074,right=.985,bottom=.238,top=.76,wspace=.27)
        fig.text(.035,.927,'两个通道的误差来源',fontsize=17,weight='bold')
        fig.text(.035,.862,'独立训练与验证  /  误差按整条链估计  /  左图为事后灵敏度检验，右图使用预设的投影',fontsize=10.5)
        for ax in (a,b):
            ax.grid(axis='y',color='#DFE7EC',lw=.75)
            ax.set_axisbelow(True)
            for sp in ax.spines.values():sp.set_color('#98A9B8')
        a.set_title(r'$\partial J$    对易子系数越大，拟合误差越大',loc='left',pad=12,fontsize=12)
        for n,c,marker,ls in [(8,'#00679B','o','-'),(12,'#AF4607','s','--')]:
            rows=R[f'dJ{n}']['sensitivity']
            scale=np.array([r['s'] for r in rows])
            y=np.array([r['se'] for r in rows])/rows[0]['se']
            a.plot(scale,y,ls,lw=2,color=c,label=f'N={n}',marker=marker,ms=4,markevery=2)
            a.annotate(f'{y[-1]:.2f}×',(1,y[-1]),xytext=(6,-3),textcoords='offset points',color=c)
        a.set(xlabel=r'系数比例 $s$  （0 为原算符，1 为完整投影）',ylabel='能隙标准误 / 原算符标准误',xlim=(-.025,1.18),ylim=(.6,8.15))
        a.set_xticks([0,.25,.5,.75,1]);a.legend(frameon=False,loc='upper left')
        b.set_title(r'$T$    N=12 的局部有效能隙',loc='left',pad=12,fontsize=12)
        b.axvspan(.72,.76,color='#F6E7C9',alpha=.85,lw=0)
        for key,color,mk,off,title in [('baseline','#00679B','o',-.004,'原算符'),('optimized','#AF4607','D',.004,'变分投影')]:
            r=R['T12'][key]
            b.errorbar(np.array(r['starts'])+.02+off,r['values'],yerr=r['se'],fmt=mk,color=color,
                    ms=4.2,elinewidth=1.1,capsize=2.3,label=title)
        b.set(xlabel='时间段中点（每段宽 0.04）',ylabel='局部有效能隙',xlim=(.278,.762),ylim=(2.20,2.414))
        b.set_xticks(np.round(np.arange(.30,.76,.08),2).tolist()+[.74])
        b.legend(frameon=False,ncol=2,loc='upper right',fontsize=9.5)
        fig.text(.035,.099,'左图每个比例都重新计算训练与验证的总误差。右图误差棒为 ±1 个标准误，两组横向错开以便阅读。',fontsize=9.7)
        fig.text(.035,.042,'浅色区域为窗后第一段。平台检查比较所有时间段，差值的不确定性包括各段之间的协方差。',fontsize=9.7)
        for ext in ('png','pdf'):fig.savefig(OUT/f'channels.{ext}',dpi=145)
        plt.close(fig)
if __name__=='__main__':
    for n in (8,12):
        path=D/f'new{n}.npz'
        assert hashlib.sha256(path.read_bytes()).hexdigest()==P['sha256'][path.name]
        with np.load(path,allow_pickle=False) as z:
            R[f'dJ{n}']=dj(z,n)
            if n==12:R['T12']=tensor(z)
    R['sources']=P['sha256']
    (OUT/'numbers.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
    plot()
