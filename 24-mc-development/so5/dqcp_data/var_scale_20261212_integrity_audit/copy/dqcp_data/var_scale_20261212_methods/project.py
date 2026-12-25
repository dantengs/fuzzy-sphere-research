"""Fixed analysis of the slope-variance budget. No reference spectra."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[var]='1'
from pathlib import Path
import hashlib,json,sys
import numpy as np
from scipy.linalg import eigh
from scipy.stats import chi2

OUT=Path(__file__).resolve().parent
D=OUT.parent/'var_scale_20261212'
keys=('phi_perp','dJ','tensor_T','dT')
def read(p):return json.loads(p.read_text(encoding='utf8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,obj):
    p.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False,default=lambda x:x.tolist())+'\n',encoding='utf8')

def arrays(n):
    path=D/f'new{n}.npz'
    assert sha(path)==read(D/'paired.json')['sha256'][path.name]
    with np.load(path,allow_pickle=False) as z:
        w=z['weight'].sum(1)
        ids=z['id']
        assert np.all(w>0) and np.array_equal(ids,np.arange(384 if n==8 else 768))
        assert len(np.unique(z['streams']))==len(ids)
        result={}
        for key in keys:
            z0=z[key].sum(axis=1)
            assert np.all(np.isfinite(z0))
            a=np.stack([z0[:,:,0,0],z0[:,:,0,1]+z0[:,:,1,0],z0[:,:,1,1]],axis=2).real
            assert np.max(np.abs(z0.imag.sum(0)))/np.max(abs(z0.sum(0)))<1e-9
            result[key]=[np.column_stack([w[sel],a[sel].reshape(sel.sum(),-1)]) for sel in (ids%3==0,ids%3!=0)]
    return result

def undo(u):return u[...,1:].reshape(u.shape[:-1]+(-1,3))
def project(y,q):return y[...,0]+q*(y[...,1]+q*y[...,2])
def asmatrix(y):
    x,b,c=y
    return np.array([[x,b/2],[b/2,c]])
def window(n):return (6,15) if n==8 else (7,18)
def coeff(n,shift=0):
    a,b=window(n)
    t=.04*np.arange(a+shift,b+shift+1)
    u=t-t.mean()
    return slice(a+shift,b+shift+1),-u/(u@u)
def gevp(y):
    a,b=asmatrix(y[2]),asmatrix(y[6])
    if np.min(np.linalg.eigvalsh(a))<=0:raise ValueError('invalid metric')
    e,v=eigh(b,a)
    if e[1]<=0 or e[1]-e[0]<1e-10 or abs(v[0,-1])<1e-12:raise ValueError('unstable eigenvector')
    return v[1,-1]/v[0,-1]

def tune(A,n,caps=(1.5,)):
    y=undo(A.sum(0))
    q=gevp(y)
    sl,h=coeff(n)
    z=undo(A)[:,sl].reshape(len(A),-1)
    centered=z-z.mean(axis=0)
    gram=centered.T@centered
    def variance(k):
        c=project(y[sl],k)
        if np.any(c<=0):return np.inf
        # d E = sum_t h_t d C_t / C_t. Denominator cancels since sum_t h_t = 0.
        d=np.outer(h/c,[1,k,k*k]).ravel()
        return (d@gram@d)*(len(A)/(len(A)-1))
    base=variance(0)
    if not 0<base<np.inf:raise ValueError('invalid training baseline')
    # Continuous root within the first crossed grid interval.
    grid=np.linspace(0.,1.,41)
    rel=np.array([variance(q*s) for s in grid])/base
    out={'raw':0.,'gevp':q}
    for cap in caps:
        ix=np.flatnonzero(rel>cap*cap)
        if not len(ix):
            s=1.
        else:
            a,b=grid[ix[0]-1],grid[ix[0]]
            for _ in range(32):
                m=(a+b)/2
                if variance(q*m)/base<=cap*cap:a=m
                else:b=m
            s=a
        out[f'cap{cap:.2f}']=q*s
    return out

def jk(d):
    return np.sqrt((len(d)-1)/len(d))*(d-d.mean(0))
def errs(x,m):return np.concatenate([jk(x[1:m+1]),jk(x[m+1:])])
def summary(x,m):
    f=errs(x,m)
    return dict(value=x[0],se=np.linalg.norm(f),training=np.linalg.norm(f[:m]),validation=np.linalg.norm(f[m:]))
def slopes(c,n):
    rows=[]
    for shift in [0,5]:
        sl,h=coeff(n,shift)
        if np.min(c[:,sl])<=0:return None
        val=np.log(c[:,sl])@h
        if min(val)<=0:return None
        rows.append(val)
    return dict(primary=rows[0],later=rows[1],drift=rows[1]-rows[0])
def flat(c,n,m):
    lo,hi=window(n)
    y=c[:,lo:hi+2]
    if y.min()<=0:return dict(status='invalid signal')
    e=-np.diff(np.log(y),axis=1)/.04
    f=errs(e,m)
    cov=f.T@f
    i,j=np.triu_indices(f.shape[1],1)
    z=np.abs(e[0,i]-e[0,j])/np.linalg.norm(f[:,i]-f[:,j],axis=0)
    worst=z.argmax()
    H=np.diff(np.eye(f.shape[1]),axis=0)
    d=H@e[0]
    stat=d@np.linalg.solve(H@cov@H.T,d)
    return dict(max_z=z[worst],over=int(sum(z>2.5)),starts=.04*(np.array([i[worst],j[worst]])+lo),
                overall_stat=stat,df=len(d),p=chi2.sf(stat,len(d)),
                positive=bool(np.min(e)>0),signal=y[0],effective=e[0],effective_se=np.sqrt(cov.diagonal()))

def one(A,B,n,ref):
    train=[tune(a,n,(1.25,1.5,2.0)) for a in [A]+[np.delete(A,i,axis=0) for i in range(len(A))]]
    pooled=B.sum(0)
    held=np.vstack((np.broadcast_to(pooled,(len(train),len(pooled))),pooled-B))
    y=undo(held)/held[:,0,None,None]
    base=slopes(project(y,0.),n)
    ans={}
    m=len(A)
    for name in train[0]:
        q=np.r_[[r[name] for r in train],np.repeat(train[0][name],len(B))]
        c=project(y,q[:,None])
        res=slopes(c,n)
        report=dict(q=q[0],q_se=np.linalg.norm(jk(q[1:m+1])),
                    s=q[0]/train[0]['gevp'],flat=flat(c,n,m))
        if res is None:
            report['status']='unresolved'
        else:
            report.update({k:summary(x,m) for k,x in res.items()},paired={k:summary(x-base[k],m) for k,x in res.items()})
            report['se_factor']=report['primary']['se']/summary(base['primary'],m)['se']
            if name in ('raw','gevp'):
                old='baseline' if name=='raw' else 'optimized'
                for label,k in [('original','primary'),('delayed','later'),('delayed_minus_original','drift')]:
                    for a in ('value','se'):
                        np.testing.assert_allclose(report[k][a],ref['ols'][label][old][a],atol=5e-10,rtol=0)
        ans[name]=report
    return ans

if __name__=='__main__':
    p=read(D/'paired.json')
    out={}
    md=['# 按训练误差限制投影强度','','各列使用同一验证组。s 为相对于完整 GEVP 的第二算符系数比例，误差倍数相对原算符。漂移是原窗整体后移 0.20 后减原窗，差值均在同一次删链内计算。最大 z 是含窗后第一段的两两斜率检查，整体 p 来自完整协方差下的常数检验，均为探索性诊断。','','| N | 通道 | 方法 | s | 验证能隙 | 对原算符配对差 | SE 倍数 | 漂移 | 最大 z | 整体 p |','|---|---|---|---:|---:|---:|---:|---:|---:|---:|']
    fmt=lambda x:f"{x['value']:.5f} ± {x['se']:.5f}"
    for n in (8,12):
        out[n]={}
        for key,(a,b) in arrays(n).items():
            z=one(a,b,n,p[str(n)]['channels'][key])
            out[n][key]=z
            for name,r in z.items():
                if 'primary' not in r:
                    md.append(f'|{n}|{key}|{name}|未解|||||||');continue
                md.append(f"|{n}|{key}|{name}|{r['s']:.3f}|{fmt(r['primary'])}|{fmt(r['paired']['primary'])}|{r['se_factor']:.2f}|{fmt(r['drift'])}|{r['flat']['max_z']:.2f}|{r['flat']['p']:.3g}|")
            print(n,key,md[-2],flush=True)
    write(OUT/'project.json',out)
    (OUT/'project.md').write_text('\n'.join(md)+'\n',encoding='utf8')
