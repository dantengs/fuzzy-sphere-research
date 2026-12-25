"""Correlated positive two-state fits. No reference energies are used by this module."""
import numpy as np
from scipy.optimize import least_squares

def weights(t,rel_cov,rho=.10):
    # C is only needed up to a common scale. Take adjacent log differences instead
    # of treating effective energies as independent, keeping the induced covariance.
    D=-np.diff(np.eye(t.size),axis=0)/np.diff(t)[:,None]
    S=D@rel_cov@D.T
    S=(1-rho)*S + rho*np.diag(np.diag(S))
    return np.linalg.solve(np.linalg.cholesky(S),D)

def solve(t,logs,W,initial=None,one=False):
    # A free amplitude is projected out: already killed by D in GLS.
    u=-W@t
    direction=(u@W)/(u@u)
    P=W-np.outer(u,direction)
    a=P@logs
    if one:
        return np.array([direction@logs,0.,0.,a@a]),True
    def response(q):
        r,d=np.exp(q)
        z=r*np.exp(-t*d)
        f=z/(1+z)
        return np.log1p(z),np.column_stack((f,-d*t*f))
    def fun(q):return P@response(q)[0]-a
    def jac(q):return P@response(q)[1]
    lim=([-16.,-7.],[7.,7.])
    starts=np.log([[.02,1.],[.05,3.],[.1,9.],[1.,2.],[.4,25.]]) if initial is None else [np.log(initial)]
    opts=[least_squares(fun,q,jac=jac,bounds=lim,ftol=2e-11,xtol=2e-11,gtol=1e-12,max_nfev=160) for q in starts]
    opt=min(opts,key=lambda o:o.cost)
    q=opt.x
    g,j=response(q)
    E=direction@(logs-g)
    ok=bool(opt.success and E>0 and not np.any(opt.active_mask) and np.linalg.cond(P@j)<1e6)
    return np.array([E,*np.exp(q),2*opt.cost]),ok

def ols(t,c,lo,hi):
    ix=(t>=lo-1.e-8)&(t<=hi+1.e-8)
    u=t[ix]-t[ix].mean()
    assert (c[:,ix]>0).all() and len(u)>1
    return -(np.log(c[:,ix])@u)/(u@u)

def jk(y,ns):
    y=np.atleast_2d(y) if y.ndim>1 else y[:,None]
    assert len(y)==1+sum(ns)
    g=np.split(y[1:],np.cumsum(ns)[:-1])
    z=np.concatenate([np.sqrt((len(x)-1)/len(x))*(x-x.mean(axis=0)) for x in g])
    v=(z*z).sum(axis=0)
    return np.sqrt(v),np.max(z*z,axis=0)/np.maximum(v,1e-70)

"""Stream after model.py. Use only Stage-1 and export joint estimates/covariances, never chain data."""
import json,hashlib
from pathlib import Path
root=Path('/nfs/work/researcher/DQCP_PQMC_20261211_so5_v2/campaigns/stage1_ed_closure_20261211/points')
keys=['phi_perp','dJ','tensor_T','dT']
def read_stage(n,arm):
    tag='N%d_g1.0'%n
    mp=root/tag/(tag+'_'+arm+'.json')
    buf=mp.read_bytes()
    d=json.loads(buf)
    p=d['plan']
    ids=[];allx=[]
    for f in d['checkpoint_files']:
        path=Path(f['path'])
        assert root in path.parents
        with np.load(path,allow_pickle=False) as z:
            assert f['chain_ids']==z['chain_ids'].tolist()
            ids.extend(f['chain_ids'])
            a=np.stack([sum(z[f'B{b}_channel_{k}'].real for b in (1,2,3)) for k in keys],axis=1)
            allx.append(a.reshape(len(a),len(keys),-1,4))
    assert ids==d['completed_chain_ids']==list(range(len(ids))) and d['g']==1.
    return np.array(p['taus']),p['multiplet_fit_window'],np.concatenate(allx),hashlib.sha256(buf).hexdigest()
def rerun(n,arm,rows):
    t,base=rows[0][:2]
    assert all(np.array_equal(t,row[0]) and base==row[1] for row in rows)
    ns=[len(row[2]) for row in rows]
    nt=len(t)
    out={};sumy=[]
    for i,k in enumerate(keys):
        parts=[r[2][:,i] for r in rows]
        cs=[x.mean(axis=-1) for x in parts]
        def repl(data):
            tot=sum(x.sum(axis=0) for x in data)
            return np.vstack([tot]+[tot+(x.sum(axis=0)-len(x)*x)/(len(x)-1) for x in data])
        X=repl(cs)
        mid=repl([x[:,:,1:3].mean(axis=2) for x in parts])
        late=[.60,1.] if n==12 else [.48,.80]
        ix=np.where((t>=base[0]-1e-9)&(t<=base[1]+1e-9))[0]
        a,b=np.split(ix,2)
        def half(c):
            return ols(t,c,t[b[0]],t[b[-1]])-ols(t,c,t[a[0]],t[a[-1]])
        old=ols(t,X,*base)
        tail=ols(t,X,*late)
        later=ols(t,X,base[0]+.20,base[1]+.20)
        anchor=ols(t,mid,*base)-ols(t,2*X-mid,*base)
        # Each row estimates the variance of a total at fixed arm sizes from the remaining chains.
        m2=[]
        for x in cs:
            u=x-x.mean(axis=0)
            m2.append(u.T@u)
        V=sum(s*nn/(nn-1) for s,nn in zip(m2,ns))
        def variances():
            yield V
            for x,s,nn in zip(cs,m2,ns):
                offset=V-s*nn/(nn-1)
                for u in x-x.mean(axis=0):
                    yield offset+(s-np.outer(u,u)*nn/(nn-1))*nn/(nn-2)
        vals=[];bad=0
        for j,S in enumerate(variances()):
            mu=X[j,1:]
            W=weights(t[1:],S[1:,1:]/np.outer(mu,mu))
            v,ok=solve(t[1:],np.log(mu),W,vals[0][1:3] if j else None)
            if not ok and j:v,ok=solve(t[1:],np.log(mu),W)
            bad+=int(not ok)
            vals.append(v)
        E,r,gap,cost=np.array(vals).T
        clean=X/(1.+r[:,None]*np.exp(-np.outer(gap,t)))
        cols=dict(original=old,late=tail,delayed=later,inner_minus_outer=anchor,gls=E,gls_minus_old=E-old,
                  ratio=r,gap=gap,raw_drift=half(X),corrected_drift=half(clean),late_minus_old=tail-old,
                  delayed_minus_old=later-old)
        y=np.column_stack(list(cols.values()))
        se,share=jk(y,ns)
        out[k]=dict(values={name:dict(estimate=float(v[0]),se=float(ss),largest_share=float(sq)) for
             (name,v),ss,sq in zip(cols.items(),se,share)},invalid=bad,score=float(cost[0]))
        sumy.append(y)
    z=np.stack(sumy,axis=2)
    cov=sum((len(x)-1)/len(x)*np.einsum('ijk,ijl->jkl',x-x.mean(axis=0),x-x.mean(axis=0)) for x in np.split(z[1:],np.cumsum(ns)[:-1]))
    print(json.dumps(dict(N=n,arm=arm,ns=ns,keys=keys,hashes=[row[-1] for row in rows],result=out,
          cov={name:s.tolist() for name,s in zip(cols,cov)}),allow_nan=False),flush=True)
if __name__=='__main__':
    arms={k:read_stage(12,k) for k in ['main','init_zeros','theta_deep']}
    for k,v in arms.items():rerun(12,k,[v])
    rerun(12,'pooled',[arms['main'],arms['init_zeros']])
    rerun(8,'main',[read_stage(8,'main')])
