from common import *
from numpy.polynomial.chebyshev import chebvander
from itertools import product

def norm(z):
    return 2*(z-z[0])/(z[-1]-z[0])-1
cheb=chebvander(norm(theta),4)
def correlation():
    H=np.kron(chebvander(norm(t[2:]),2),chebvander(norm(theta),5))
    Z=[]
    for p in range(1,5):
        data=Q[p,2:].ravel()
        err=sigma[p,2:].ravel()
        c=np.linalg.lstsq(H/err[:,None],data/err,rcond=None)[0]
        Z.append((data-H@c)/err)
    ZZ=np.array(Z)@np.array(Z).T
    D=np.sqrt(np.diag(ZZ))
    R=.95*(ZZ/np.outer(D,D))+.05*np.eye(4)
    return R,Z
R,Z=correlation()
local=['MC_noFS','CFP_noFS','MC_FS','CFP_FS','DQCP079_FS']
full=['ODE_'+s for s in local[:4]]
joint=['Joint_'+s for s in local]
tasks=[]
for block,pan,models in [('local',range(5),local),('global',range(5),full),('joint9',[4],joint)]:
    for p,idx,m in product(pan,[2,3],models):
        tasks.append((len(tasks),block,p,idx,m))

def key(task):
    i,block,p,idx,m=task
    return dict(task=i,block=block,panel='all_S1' if block=='joint9' else labels[p],Nmin=N[idx],model=m)
def tc(task):
    i,block,p,idx,m=task
    return dict(fs='noFS' not in m,mc='MC' in m,cfp='CFP' in m,dq='DQCP' in m,
                glob=block=='global',joint=block=='joint9')
def initial(task):
    """Saved once per task. Actual numbers retained in starts.csv."""
    i,block,p,idx,m=task
    options=tc(task)
    rng=np.random.default_rng(np.random.SeedSequence([34815709,i]))
    fs,mc,cfp,dq,glob,joint=options.values()
    low,high=[],[]
    def add(name,lo,hi):
        names.append(name);low.append(lo);high.append(hi)
    names=[]
    if glob:
        w=sigma[p,-1]
        center=np.linalg.lstsq(cheb/w[:,None],g[p,-1]/w,rcond=None)[0]
        span=np.array([.15,.2,.15,.1,.1])
        for h,(c,e) in enumerate(zip(center,span)):add('u'+str(h),c-e,c+e)
        if mc:
            add('b1',-8,8);add('b2',-15,15)
        else:
            add('g0',.1,.85);add('gi',.03,.6);add('k0',.05,25)
    else:
        deg=1 if cfp and fs and not joint else 2
        x=theta[7:]-theta[-1]
        poly=np.vander(x,deg+1,increasing=True)
        w=sigma[p,-1,7:]
        center=np.linalg.lstsq(poly/w[:,None],g[p,-1,7:]/w,rcond=None)[0]
        if mc:add('p0',-.45,.35)
        elif dq:add('p0',-.60,-.002 if joint else -.001)
        elif joint:add('p0',-2.5,2.5)
        else:add('p0',-.35,.35)
        wide=cfp and joint
        add('p1',-8 if wide else -1.5,2 if wide else .5)
        if deg==2:add('p2',-8 if wide else -2.5,8 if wide else 2.5)
        if mc:add('h',-3,3)
        if dq:
            if not joint:add('r',rd[p],.88)
            add('y',-2.5,-.05)
        if cfp:
            if not joint:
                add('g0',.08,.85);add('b',.005,.4)
            add('kappa',.05,15 if joint else 20)
    if fs:
        if not joint:
            d=2 if glob or mc else 1
            for h,e in enumerate([.4 if glob else .5,1.5,2][:d+1]):add('c'+str(h),-e,e)
        add('omega',1,4)
    lo,hi=np.array(low),np.array(high)
    starts=[]
    for j in range(14 if glob else (28 if joint else 16)):
        perturb=bool(j)
        v={}
        if glob:
            c=center+(rng.uniform(-.22,.22,5)*span if perturb else 0)
            v.update({'u'+str(n):z for n,z in enumerate(c)})
            if mc:
                v.update(b1=rng.uniform(-7,7) if perturb else 1.,b2=rng.uniform(-13,13) if perturb else 0.)
            else:
                v.update(g0=rng.uniform(.12,.8) if perturb else r[p],
                         gi=rng.uniform(.04,.4) if perturb else .15,
                         k0=np.exp(rng.uniform(-1.5,2.2)) if perturb else 2.)
        else:
            c=center.copy()
            if mc:
                c[0]-=r[p]
                v.update(h=rng.uniform(-2.9,2.9) if perturb else 0.)
            elif dq:
                target=rng.uniform(rd[p],.85) if perturb and not joint else rd[p]+(.02 if not joint else 0.)
                c[0]-=target
                if not joint:v.update(r=target)
                v.update(y=-np.exp(rng.uniform(-2.8,.8)) if perturb else -.35)
            elif joint:
                c[0]-=r[p]
                c*=rng.uniform(2,18) if perturb else 6.
                v.update(kappa=np.exp(rng.uniform(-2.9,2.3)) if perturb else .3)
            else:
                v.update(g0=rng.uniform(.13,.78) if perturb else r[p],
                         b=np.exp(rng.uniform(-5,-1.15)) if perturb else .03,
                         kappa=np.exp(rng.uniform(-2.8,2.8)) if perturb else 1.)
                c[0]-=v['g0']
            if perturb:c+=rng.uniform(-1,1,deg+1)*np.array([.04,.13,.15])[:deg+1]*(7 if wide else 1)
            v.update({'p'+str(n):z for n,z in enumerate(c)})
        if fs:
            v.update(omega=rng.uniform(1.05,3.95) if perturb else 2.)
            if not joint:
                for n in range(d+1):v['c'+str(n)]=rng.uniform(-.005,.005) if perturb else 0.
        par=np.clip([v[name] for name in names],lo+1e-7,hi-1e-7)
        if not glob and not dq:
            for _ in range(40):
                initial=poly@par[:deg+1]
                iv=dict(zip(names,par))
                if mc:
                    if np.min(1-initial*iv['h']*np.expm1(t[idx]*y)/y)>.1:break
                    par[names.index('h')]*=.6
                else:
                    b=iv.get('b',1.)
                    k=iv['kappa']
                    angle=np.arctan(initial*np.sqrt(k/b))-np.sqrt(b*k)*t[idx]
                    if np.max(angle)<np.pi/2-.08:break
                    par[names.index('kappa')]=max(k*.6,.050001)
        starts.append(par)
    return names,lo,hi,starts

def analytic_flow(v,der,tx,x,mc,dq):
    """tx,x vectors over flattened (N,j) cells. Exact z, derivatives and distance to pole."""
    P=v['p0']+v['p1']*x+v.get('p2',0.)*x*x
    dP=der['p0']+x[:,None]*der['p1']+(x*x)[:,None]*der.get('p2',0.)
    if dq:
        z=P*np.exp(v['y']*tx)
        return z,np.exp(v['y']*tx)[:,None]*dP+(tx*z)[:,None]*der['y'],np.ones_like(z),dP*0
    if mc:
        T=np.expm1(y*tx)/y
        margin=1-T*v['h']*P
        dmargin=-T[:,None]*(v['h']*dP+P[:,None]*der['h'])
        denom=np.maximum(margin,1e-5)
        z=P*np.exp(y*tx)/denom
        dz=(np.exp(y*tx)[:,None]*dP-(z*(margin>1e-5))[:,None]*dmargin)/denom[:,None]
    else:
        b,k=v.get('b',1.),v['kappa']
        A,H=np.sqrt(b/k),np.sqrt(b*k)
        dA=A/2*(der.get('b',0.)/b-der['kappa']/k)
        dH=H/2*(der.get('b',0.)/b+der['kappa']/k)
        margin=np.pi/2-np.arctan(P/A)+H*tx
        dmargin=tx[:,None]*dH-(A*dP-P[:,None]*dA)/(A*A+P*P)[:,None]
        tan=np.tan(np.pi/2-np.maximum(margin,1e-5))
        z=A*tan
        dz=tan[:,None]*dA-(A*(1+tan*tan)*(margin>1e-5))[:,None]*dmargin
    return z,dz,margin,dmargin
def protect(margin,dmargin):
    return 1e6*np.minimum(margin-1e-5,0),1e6*(margin[:,None]<1e-5)*dmargin

def make_local(task,names):
    _,_,p,idx,m=task
    opt=tc(task)
    mc,dq,fs=opt['mc'],opt['dq'],opt['fs']
    der=dict(zip(names,np.eye(len(names))))
    tx,x=map(np.ravel,np.meshgrid(t[idx:],theta[7:]-theta[-1],indexing='ij'))
    G,E=g[p,idx:,7:].ravel(),sigma[p,idx:,7:].ravel()
    def fun(a):
        v=dict(zip(names,a))
        z,dz,margin,dmargin=analytic_flow(v,der,tx,x,mc,dq)
        pred=z+v.get('r',v.get('g0',r[p]))
        J=dz+der.get('r',der.get('g0',0.))
        if fs:
            F=np.exp(-tx*v['omega'])
            f=F*(v['c0']+v['c1']*x+v.get('c2',0.)*x*x)
            pred+=f
            J+=F[:,None]*(der['c0']+x[:,None]*der['c1']+(x*x)[:,None]*der.get('c2',0.))-(tx*f)[:,None]*der['omega']
        pen,Jpen=protect(margin,dmargin)
        return (pred-G)/E,J/E[:,None],pen,Jpen,dict(pole_margin=min(margin))
    return fun

