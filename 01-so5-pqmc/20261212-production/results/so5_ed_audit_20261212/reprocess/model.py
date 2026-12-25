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

