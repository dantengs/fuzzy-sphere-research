"""Independent checks against direct integration, finite differences and GLS."""
import numpy as np
from scipy.integrate import solve_ivp
import models, ode
from starts import starts


def reference(f,w):
    d=dict(zip(f.names,w))
    if f.global_fit:
        start=w[:16]
        if f.real:
            def rhs(_,g):
                z=g-f.r
                return g*z*(models.Y/f.r+d['b1']*z+d.get('b2',0)*z*z)
        else:
            def rhs(_,g):
                z=g-d['g0']
                return -d['k0']*g*(z*z+d['gi']**2)*(1+d.get('s',0)*z/max(d['g0'],.9-d['g0']))
    else:
        start=d.get('p0',0)+d['p1']*f.x+d['p2']*f.x**2
        if f.real:
            def rhs(_,z):
                return models.Y*z+d['h']*z*z
        else:
            def rhs(_,z):
                return -d['b']-d['kappa']*z*z
    sol=solve_ivp(rhs,[0.,f.t[0]],start,t_eval=f.times,method="DOP853",rtol=2.e-12,atol=2.e-14)
    assert sol.success
    z=sol.y.T[::-1]
    M=np.exp(-d.get('omega',0)*f.T)
    if f.joint:
        fit=np.empty_like(f.target)
        for m in range(4):
            a=d.get('a'+str(m),1)
            fit[:,:,m]=d.get('q'+str(m),models.QS[m+1])-a*z+d['d'+str(m)]*z*z+M*(
                    d.get('C'+str(m),0)+d.get('D'+str(m),0)*f.x)
    elif f.global_fit:
        fit=z+M*(d.get('c0',0)+d.get('c1',0)*start+d.get('c2',0)*start**2)
    else:
        fit=d.get('g0',f.r)+z+M*(d.get('c0',0)+d.get('c1',0)*f.x+d.get('c2',0)*start)
    return fit


def verify(f,w,R):
    fit=f.full(w,24) if f.global_fit else f.near(w)
    ref=reference(f,w)
    chi=f.fun(w)@f.fun(w)
    err=(ref-f.target)/f.sigma
    chi_ref=np.sum(err**2) if not f.joint else np.sum((err@np.linalg.inv(R))*err)
    ret=dict(dop853_max_sigma=float(np.max(abs((fit[0]-ref)/f.sigma))),dchi_dop=float(chi_ref-chi))
    if f.global_fit:
        fine=f.full(w,192)
        if fine is None:
            ret['fine_guard']=True
        else:
            ret.update(fine_guard=False, rk192_max_sigma=float(np.max(abs((fine[0]-fit[0])/f.sigma))),
                     dchi192=float(np.sum(((fine[0]-f.target)/f.sigma)**2)-chi))
    ret['warn']=bool(ret['dop853_max_sigma']>.01 or abs(ret['dchi_dop'])>.1 or
                     ret.get('fine_guard',False) or ret.get('rk192_max_sigma',0)>.01 or
                     abs(ret.get('dchi192',0))>.1)
    return ret


def synthetic():
    u=ode.check()
    Q=np.tile(np.linspace(.8,.53,16)[None,:,None],(8,1,5))
    S=np.full_like(Q,.003)
    R=.55*np.eye(4)+.45
    stats={}
    for block,models_in_block in models.TASK.items():
        for model in models_in_block:
            f=models.Fit(block,"fig2_a" if block in ["local","global"] else "all_S1",25,model,Q,S,R)
            w=(f.hi+f.lo)/2.
            for name,b in dict(p1=.22,p2=.07,kappa=2.5,b=.024,h=1.3,gi=.2,g0=.51,s=.28,k0=4.,
                               b1=2.,b2=1.4,c0=.001,c1=-.003,c2=.014,d0=1.3,C0=.001,D1=.004).items():
                if name in f.ind:
                    w[f.ind[name]]=b
            if f.global_fit:
                w[:16]=np.linspace(.03,.51,16)
            w=np.clip(w,f.lo,f.hi)
            jac=f.jac(w)
            h=2.e-6
            fd=np.array([(f.fun(w+h*e)-f.fun(w-h*e))/(2*h) for e in np.eye(f.k)]).T
            diff=np.max(abs(fd-jac)/(1+abs(jac)))
            vals=verify(f,w,R)
            assert diff<2.e-5 and vals['dop853_max_sigma']<1.e-4,(model,diff,vals)
            starts_seen=len(list(starts(f,{})))
            stats[block+'_'+model]=dict(jac_rel_abs=diff,starts=starts_seen,**vals)
    return dict(ode=u,tests=stats)

if __name__=="__main__":
    import json
    print(json.dumps(synthetic()))

