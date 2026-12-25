"""Positive two-exponential fits after projection and on the original signal."""
from project import OUT,arrays,undo,project,keys,tune,write,summary,read,sha
import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit
from scipy.stats import chi2
from functools import lru_cache

# log C(t) = a - E t + log(1+r exp(-g t)), t relative to first included time.
# The intercept and E are solved analytically at every (log r, log g).
lo=np.array([-13.,np.log(.03)])
hi=np.array([6.,np.log(40.)])

@lru_cache(maxsize=8)
def grid(k):
    t=.04*np.arange(k)
    r,g=np.meshgrid([-10,-7,-5,-4,-3,-2,-1,0,1,2,4,5.8],np.log([.035,.1,.4,1,2,4,6,9,14,22,32,39]))
    u=np.stack([r.ravel(),g.ravel()],axis=1)
    return t,u,np.logaddexp(0,u[:,:1]-np.exp(u[:,1:])*t)

def log_data(rows,q,start):
    c=project(undo(rows),q)[:,start:]
    w=rows[:,0]
    y=c.sum(0)
    if np.min(y)<=0:raise ValueError('nonpositive data')
    # ratio-of-sums influence functions for log C, not the log of each chain
    d=c/y-w[:,None]/w.sum()
    return np.log(y/w.sum()),d.T@d*(len(w)/(len(w)-1))

def model(A,B,q,start):
    ya,Sa=log_data(A,q,start)
    yb,Sb=log_data(B,q,start)
    t,u,values=grid(len(ya))
    cov=.90*Sa+.10*np.diag(Sa.diagonal())
    W=np.linalg.inv(np.linalg.cholesky(cov))
    X=np.column_stack([np.ones(len(t)),-t])
    M=np.linalg.pinv(W@X)@W
    F=W@(np.eye(len(t))-X@M)

    def fit(y):
        d=(values-y)@F.T
        order=np.argsort(np.sum(d*d,axis=1))
        seeds=[u[order[0]],next(u[j] for j in order if np.linalg.norm(u[j]-u[order[0]])>2.)]
        def residual(p):return F@(np.logaddexp(0,p[0]-np.exp(p[1])*t)-y)
        def jac(p):
            v=-np.exp(p[1])*t
            b=expit(p[0]+v)
            return F@np.column_stack([b,b*v])
        solutions=[least_squares(residual,x,jac=jac,bounds=(lo,hi),max_nfev=150,ftol=1e-11,gtol=1e-9,xtol=1e-10) for x in seeds]
        sol=min(solutions,key=lambda z:z.cost)
        lr,lg=sol.x
        shape=np.logaddexp(0,lr-np.exp(lg)*t)
        a,e=M@(y-shape)
        single=X@(M@y)
        double=X@[a,e]+shape
        d=np.exp(lg)*t
        p=expit(lr-d)
        H=np.column_stack([X,p,-p*d])
        flag=not sol.success or e<=0 or np.min(np.minimum(hi-sol.x,sol.x-lo))<1e-3
        return np.array([e,np.exp(lr),np.exp(lg),(M@y)[1],float(flag)]),single,double,H

    train,s1,s2,_=fit(ya)
    val,_,d2,H=fit(yb)
    # Loss difference on the held-out log data, using the same metric for both forecasts.
    loss=lambda pred:float(np.linalg.norm(W@(yb-pred))**2/(1+len(A)/len(B))/len(t))
    l1,l2=loss(s1),loss(s2)
    # Satterthwaite approximation for the residual in a fixed, possibly misspecified metric.
    P=np.eye(len(t))-(W@H)@np.linalg.pinv(W@H)
    R=P@W@Sb@W.T@P.T
    dof=np.trace(R)**2/np.sum(R*R)
    p=chi2.sf(np.linalg.norm(W@(yb-d2))**2*dof/np.trace(R),dof)
    return np.r_[val,l1,l2,l2-l1,p,train[4]]

def groups(row):
    return (np.delete(row,idx,axis=0) for idx in np.split(np.arange(len(row)),32))

def summarize(z):
    r={k:summary(z[:,i],32) for k,i in [('energy',0),('r',1),('gap',2),('single',3),('loss_change',7)]}
    r.update(loss_one=z[0,5],loss_two=z[0,6],p=z[0,8],invalid_val=int(z[:,4].sum()),invalid_train=int(z[:,9].sum()))
    flags=[]
    if r['invalid_val']:flags.append('boundary')
    if r['p']<.01:flags.append('residual')
    if any(r[k]['value']<2*r[k]['se'] for k in ['r','gap']):flags.append('weak mode')
    if r['invalid_train']:flags.append('prediction unstable')
    r['flags']=flags
    return r

def analyze(A,B,n):
    out={}
    splits=[(A,B)]+[(a,B) for a in groups(A)]+[(A,b) for b in groups(B)]
    qs=[tune(a,n)['cap1.50'] for a,b in splits]
    for key,coeff in [('raw',np.zeros(65)),('limited',qs)]:
        result={}
        for start in (1,3):
            z=np.stack([model(a,b,q,start) for (a,b),q in zip(splits,coeff)])
            result[start]=z
        early=summarize(result[1]);late=summarize(result[3])
        diff=summary(result[3][:,0]-result[1][:,0],32)
        out[key]=dict(full=early,shift=late,delta=diff)
        if abs(diff['value'])>2.5*diff['se']:early['flags'].append('window')
    return out

def table(res):
    lines=['# 正双指数与投影后正双指数','',
      'a − E₀ t + log(1 + r exp(−g t)) 拟合 log C，t 从所用时间窗起点计，r 为起点的激发态与最低态权重之比。原始曲线与训练噪声上限 1.50 的投影曲线分别拟合。训练和验证各分 32 个相同大小的连续链号组，训练删组时重算系数与训练协方差，验证删组固定二者。协方差收缩 10%。不读取 ED。','',
      '预测损失为训练曲线拟合对验证组 log 曲线的每点加权残差，权重按两组均值之差的预期协方差构造。损失变化为双态减单态，负值代表双态泛化更好。只在同一曲线上比较。残差 p 按固定权重和局部线性近似校准。标记包括边界或未收敛、p < 0.01、r 或 g 不足两倍统计误差、删组训练拟合失败、改窗差超过 2.5 倍配对误差。未通过的行保留诊断数值。','',
      '|N|通道|方法|起点|E₀|r|g|残差 p|预测损失变化|标记|',
      '|---|---|---|---:|---:|---:|---:|---:|---:|---|']
    for n,ch in res.items():
        for k,methods in ch.items():
            for method,pair in methods.items():
                for win,label in [('full','0.04'),('shift','0.12')]:
                    r=pair[win]
                    def fmt(k):return f"{r[k]['value']:.5g} ± {r[k]['se']:.3g}"
                    lines.append('|'+ '|'.join([str(n),k,method,label,fmt('energy'),fmt('r'),fmt('gap'),f"{r['p']:.3g}",fmt('loss_change'),', '.join(r['flags']) or '—'])+'|')
    (OUT/'scalar.md').write_text('\n'.join(lines)+'\n',encoding='utf8')

if __name__=='__main__':
    ans={}
    for n in (8,12):
        ans[n]={}
        for k,(a,b) in arrays(n).items():
            ans[n][k]=analyze(a,b,n)
            print(n,k,[(m,round(x['full']['energy']['value'],4),round(x['full']['energy']['se'],4),x['full']['flags']) for m,x in ans[n][k].items()],flush=True)
    write(OUT/'scalar.json',ans)
    table(ans)
