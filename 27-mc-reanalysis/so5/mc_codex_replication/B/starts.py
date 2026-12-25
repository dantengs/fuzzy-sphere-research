"""Starting points. No residual-dependent changes to the number of trials."""
import numpy as np
from scipy.optimize import lsq_linear
from ode import grid_trajectories

PARENTS={
 'boot_fs_any':['boot_nofs','boot_fs_in','boot_fs_out'],
 'nordic_nofs_6p':['cfp_nofs_6p'],
 'nordic_fs_8p':['cfp_fs_8p'],
 'cfp_fs_10p':['cfp_nofs_6p','cfp_fs_8p'],
 'ode_fs_qrt_boot_any':['ode_fs_qrt_boot_in','ode_fs_qrt_boot_out','ode_nofs_boot4','ode_fs_cub_boot'],
 'ode_fs_qrt_cfp':['ode_nofs_cfp4','ode_fs_cub_cfp'],
 'j_boot_fs_any':['j_boot_nofs','j_boot_fs_in','j_boot_fs_out'],
 'j_cfp_fs_strict':['j_cfp_nofs'],
 'j_nordic_fs':['j_cfp_fs_strict','j_cfp_nofs'],
}


def boxed_projection(A,B,lo,hi):
    return lsq_linear(A,B,bounds=(lo,hi),method='bvls',tol=1.e-9).x


def near_start(f,i):
    rng=f.rng
    b=f.ind
    w=np.zeros(f.k)
    end=(1-f.target[-1,:,-1]) if f.joint else f.target[-1]
    if f.real:
        center=f.r
        w[b['h']]=([0.,1.2,2.6,-1.5][i] if i<4 else rng.uniform(-2.9,2.9))
    else:
        center=np.clip(end[-1]+[0.,.02,.06,-.05][i] if i<4 else
                       (.5*(end[-1]+rng.uniform(.1,.8)) if i%3 else rng.uniform(.15,.65)),.15,.65)
        if not f.joint:
            w[b['g0']]=center
        w[b['b']]=[.04,.09,.03,.02][i] if i<4 else np.exp(rng.uniform(np.log(.008),np.log(.28)))
        w[b['kappa']]=[4.,1.,8.,.05][i] if i<4 else np.exp(rng.uniform(np.log(.05),np.log(22.)))
    u=np.linalg.lstsq(f.design,end-center,rcond=None)[0]
    if i>=4:
        u+=rng.normal(size=f.np0)*np.array([.085,.2,.24])[-f.np0:]
        if i%4==0 and not f.small:
            u[0]=rng.uniform(f.lo[0],f.hi[0])
    w[:f.np0]=u
    if f.fs:
        w[b['omega']]=[1.05,1.5,2.5,3.9][i] if i<4 else rng.uniform(1,4)
    w=np.clip(w,f.lo,f.hi)
    for _ in range(20):
        result=f.near(w)
        if result is not None and np.max(abs(result[2]))<2.:
            break
        w[:f.np0]*=.7
        if f.real:
            w[b['h']]*=.6
        else:
            w[b['b']]*=.55
            w[b['kappa']]*=.55
        w=np.clip(w,f.lo,f.hi)
    assert result is not None
    if f.linear_start<f.k:
        L=f.linear_start
        r,J=f.pack(*result[:2])
        w[L:]=boxed_projection(J[:,L:],J[:,L:]@w[L:]-r,f.lo[L:],f.hi[L:])
    return np.clip(w,f.lo,f.hi)


def full_start(f,i):
    w=np.zeros(f.k)
    b=f.ind
    rng=f.rng
    if f.real:
        b1,b2=[(0.,0.),(2.,0.),(-3.,-4.),(5.,8.),(-1.,4.),(2.,-4.),
               (6.,0.),(-4.,5.)][i] if i<8 else (rng.uniform(-7,7),rng.uniform(-12,12))
        w[b['b1']]=b1
        if f.quartic:
            w[b['b2']]=b2
    else:
        d,a,k,s=[(0,.14,5.,0.),(.04,.1,8.,.48),(-.11,.25,4.,-.5),(.1,.2,3.,-.6),
                 (-.04,.05,12.,.75),(.05,.07,18.,.3),(-.08,.15,6.,-.45),
                 (.025,.24,1.5,.4)][i] if i<8 else (
                    rng.uniform(-.15,.14),rng.uniform(.04,.35),np.exp(rng.uniform(-.8,3)),rng.uniform(-.85,.85))
        w[b['g0']]=f.r+d
        w[b['gi']]=a
        w[b['k0']]=k
        if f.quartic:
            w[b['s']]=s
    if f.fs:
        w[b['omega']]=[1.05,1.6,2.45,3.4][i] if i<4 else rng.uniform(1.,4.)
    w=np.clip(w,f.lo,f.hi)
    grid=np.unique(np.r_[np.linspace(.001,.9,241),f.lo[:16],f.hi[:16]])
    allowed=(grid[:,None]>=f.lo[:16])&(grid[:,None]<=f.hi[:16])
    for _ in range(24):
        c,_=f.coeff(w)
        paths=grid_trajectories(grid,f.t,c)
        valid=allowed & np.isfinite(paths).all(axis=0)[:,None]
        if valid.any(axis=0).all():
            break
        if f.real:
            w[16:f.beta_end]*=.6
        else:
            w[b['k0']]*=.6
        w=np.clip(w,f.lo,f.hi)
    assert valid.any(axis=0).all()
    if f.fs:
        mult=np.exp(-f.T*w[b['omega']])
        D=mult[:,:,None]*np.column_stack([np.ones(len(grid)),grid,grid**2])
        if i>=4 and i%2==0:
            w[-3:]=rng.normal(size=3)*[.004,.025,.05]
    for step in range(3 if f.fs else 1):
        y=paths + (D@w[-3:] if f.fs else 0.)
        chi=(((y[:,:,None]-f.target[:,None,:])/f.sigma[:,None,:])**2).sum(axis=0)
        col=np.argmin(np.where(valid,chi,np.inf),axis=0)
        w[:16]=grid[col]
        if f.fs:
            A=(D[:,col,:]/f.sigma[:,:,None]).reshape(-1,3)
            B=((f.target-paths[:,col])/f.sigma).ravel()
            w[-3:]=boxed_projection(A,B,f.lo[-3:],f.hi[-3:])
    return np.clip(w,f.lo,f.hi)


def starts(f,prior):
    count=16 if f.global_fit else (32 if f.joint else 24)
    for i in range(count):
        yield str(i),(full_start(f,i) if f.global_fit else near_start(f,i))
    for name in PARENTS.get(f.model,[]):
        if name not in prior:
            continue
        w=np.array([prior[name].get(k,2. if k=='omega' else 0.) for k in f.names])
        assert np.all(w>=f.lo) and np.all(w<=f.hi)
        yield name,w

