"""Exploratory checks after the primary analysis. Folds overlap, never pool as independent."""
import matrix_fit as m
from project import *
from scalar import model

def matrix(A,B,n,k,sh):
    a=undo(A)[:,1:].copy()
    b=undo(B)[:,1:].copy()
    a[:,:,1]*=.5
    b[:,:,1]*=.5
    scale=np.sqrt(a.sum(axis=0)[0,::2]/A[:,0].sum())
    weights=m.pack(np.outer(scale,scale))
    y,cov=m.moments((a/weights).reshape(len(a),-1),A[:,0])
    held=(b.sum(axis=0)/weights/B[:,0].sum()).ravel()
    t=.04*np.arange(a.shape[1])
    W=np.linalg.inv(np.linalg.cholesky(((1-sh)*cov+sh*np.diag(cov.diagonal()))/len(B)))
    start=m.seeds(y,k)
    first,xx=m.fit(y,t,W*np.sqrt(len(A)/len(B)),start)
    second,_=m.fit(held,t,W,[xx.x]+start)
    score=np.linalg.norm(W@(m.design(xx.x,t)-held))**2/(1+len(B)/len(A))/len(y)
    return dict(energy=second['E'][0],flags=second['flags'],Q=second['Q'],loss=score,training_flags=first['flags'])

def check():
    # Synthetic input. Positive two-exponential signal and correlated, zero-sum amplitude noise.
    rng=np.random.default_rng(7752)
    t=.04*np.arange(26)
    amps=np.array([[1.,.4],[.5,-.6]])
    y=sum(np.exp(-e*t[:,None])*np.array([a*a,2*a*b,b*b]) for (a,b),e in zip(amps,[2.15,6.3]))
    z=rng.normal(0,.002,(160,*y.shape))
    z-=z.mean(axis=0)
    m0=(1+z)*y
    data=np.column_stack([np.ones(len(z)),m0.reshape(len(z),-1)])
    np.testing.assert_allclose(model(data,data,0.,1)[:3],[2.15,.25*np.exp(-(6.3-2.15)*.04),4.15],rtol=1.e-7)
    q=gevp(y)
    np.testing.assert_allclose(q,.5/.6,atol=1e-10)
    np.testing.assert_allclose(-np.diff(np.log(project(y,q)))/.04,2.15,atol=1.e-11)
    print('synthetic two-state recovery passed')

if __name__=='__main__':
    check()
    main=read(OUT/'project.json')
    reference=read(OUT/'stress.json')
    out=[]
    lines=['# 轮换分组与协方差敏感性','',
      '补充分析。训练编号指链号除以 3 的余数，其余链进入验证组。0 是原分组。轮换后的验证集彼此重叠，不能当成独立重复。矩阵拟合同时改变协方差收缩强度。下表均为中心值，与主分析共用数据。预测损失为三态减二态，负值代表三态在同一度量下的预测较好。预警只检查本次优化器，不替代完整删组及残差检查。','',
      '|N|通道|训练编号|向对角收缩|原算符|1.5 倍限制|s|矩阵二态|矩阵三态|预测损失差|优化器预警|',
      '|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|']
    for n in (8,12):
        for key,(a,b) in arrays(n).items():
            X=np.zeros((len(a)+len(b),a.shape[1]))
            mask=np.arange(len(X))%3
            X[mask==0]=a
            X[mask!=0]=b
            for f in range(3):
                A=X[mask==f]; B=X[mask!=f]
                q=tune(A,n)
                y=undo(B.sum(0))
                sl,h=coeff(n)
                vals={name:h@np.log(project(y[sl],v)) for name,v in q.items()}
                for sh in [.05,.10,.30]:
                    two,three=[matrix(A,B,n,k,sh) for k in (2,3)]
                    if f==0 and sh==.1:
                        for k in q:
                            np.testing.assert_allclose(vals[k],main[str(n)][key][k]['primary']['value'],atol=1e-9)
                        for item,k in [(two,'2'),(three,'3')]:
                            np.testing.assert_allclose(item['loss'],reference[str(n)][key]['1'][k]['losses'][0],rtol=5e-5)
                    change=three['loss']-two['loss']
                    s=q['cap1.50']/q['gevp']
                    out.append(dict(n=n,key=key,fold=f,shrink=sh,vals=vals,s=s,two=two,three=three,change=change))
                    flags=two['flags']+three['flags']+two['training_flags']+three['training_flags']
                    lines.append(f"|{n}|{key}|{f}|{sh:.2f}|{vals['raw']:.5f}|{vals['cap1.50']:.5f}|{s:.3f}|{two['energy']:.5f}|{three['energy']:.5f}|{change:.3f}|{','.join(flags) or '—'}|")
    write(OUT/'robust.json',out)
    (OUT/'robust.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
