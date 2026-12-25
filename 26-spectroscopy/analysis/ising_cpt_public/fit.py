"""Projection of per-spectrum energy units. No use of sigma or epsilon dimensions as fit inputs."""
from cpt import TRAIN,HOLD,HARD,TAGS,matrices,CB,ffks,rows,np,write,HS
from scipy.optimize import least_squares
import json
# Fig. 8 sole baseline. At N=17 the h=3.16 point appears twice, use once.
data=rows('spectrum')+rows('fig10')[:-1]
N,H=np.array([[r['N'],r['h']] for r in data]).T
obs=np.array([[r[l] for l in TAGS+['ep']] for r in data])
labels=TAGS+['ep']
slices={l:labels.index(l) for l in labels}
idx=lambda keys:[slices[k] for k in keys]
tr=idx(TRAIN)
check=idx(HOLD)
def rms(v):return float(np.mean(v**2)**.5) if v.size else np.nan
def thermal_subset(d,fs):
    # Selected scalar intermediate states only. Exact gap subtraction within this
    # projected sector. The scalar Ward identities below follow from (47).
    s,e=d
    def lap(x,r):return (e-r)*(e-r-1)/np.sqrt(12*x*(2*x-1))
    shifts=dict.fromkeys(['vac']+TAGS+['ep'],0.)
    pairs=[('vac','e',e,1.),('vac','e20',e+2,lap(e,0)),
           ('e','e20',2,fs[0,1]*lap(e,0)),('e','ep',HS[1]-e,fs[1,1]),
           ('s','s20',2,fs[0,0]*lap(s,0)),('e20','ep',HS[1]-e-2,fs[1,1]*lap(e,HS[1]-e))]
    for a,b,delta,w in pairs:
        if abs(delta)<1.e-7: raise ValueError('resonance')
        shifts[a]-=w*w/delta
        shifts[b]+=w*w/delta
    return np.array([shifts[k]-shifts['vac'] for k in TAGS])

def fit(model='E',lo=8,hi=32,fs=CB,shift=0,obs=obs,extra=(),start=(.65,1.25),fixed_h=False,skip=None,dh=False,second=False):
    # A eps, B + eps', C + C4, D + T', E D+curv, E3 C+curv. F,G higher analytic terms.
    six=model.endswith('6')
    model=model.removesuffix('6')
    m={'A':1,'B':2,'C':3,'D':4,'E':4,'E3':3,'F':4,'G':4,'E1':1,'E2':2}[model]
    inscan=(lo<=17<=hi) and not fixed_h
    use=(N>=lo)&(N<=hi)&((H==3.16)|inscan)
    if skip is not None:use=use&(abs(H-skip)>1.e-6)
    v=(N-hi>0)&(H==3.16)
    grid=use&(H==3.16)
    x=(N-shift)/(16-shift)
    z=(H-3.16)*100
    params=['a']+(['b'] if inscan else [])+['w','z','t'][:m-1]
    if model[0] in 'EFG':params+=['c']
    if model in ['F','G']:params+=['z2']
    if model=='G':params+=['w2']
    if six:params+=['u6']
    if dh and inscan: params+=['dhw','dhz']
    tr=idx(TRAIN+list(extra))
    assert not set(tr)&set(check)
    base_obs=obs[:,tr]
    denom=np.sum(base_obs**2,axis=1)
    def form(p):
        d=p[:2];b,M,h=matrices(d,fs,six)
        a=dict(zip(params,p[2:]))
        u=np.column_stack([a['a']+a.get('b',0)*z+a.get('c',0)/x,
                           a.get('w',0)+a.get('w2',0)/x+a.get('dhw',0)*z,a.get('z',0)+a.get('z2',0)/x+a.get('dhz',0)*z,
                           np.full(len(x),a.get('t',0))]+([np.full(len(x),a['u6'])] if six else []))*x[:,None]**((3-h)/2)
        y=b+u@M.T
        if second:y+=u[:,0:1]**2*thermal_subset(d,fs)
        scale=np.sum(base_obs*y[:,tr],axis=1)/denom
        return y,scale,u,M
    def residual(p):
        y,scale,*_=form(p)
        res=y[:,tr]-scale[:,None]*base_obs
        return res[use].ravel()
    z0=[*start]+[.005 if l=='b' else 0. for l in params]
    bounds=([.500001,.500001]+[-np.inf]*len(params),[3.,3.]+[np.inf]*len(params))
    res=least_squares(residual,z0,bounds=bounds,ftol=2e-12,xtol=2e-12,gtol=2e-12,max_nfev=900)
    p=res.x
    y,scale,u,M=form(p)
    assert np.all(scale>0)
    scaled=scale[:,None]*obs
    e=y-scaled[:,:len(TAGS)]
    co=dict(zip(params,p[2:]))
    hc=3.16-.01*co['a']/co['b'] if inscan else np.nan
    hh=3.16-.01*(co['a']+co.get('c',0)*(16-shift)/(17-shift))/co['b'] if inscan else np.nan
    ratios=obs[:,:len(TAGS)]/obs[:,0:1]
    eratio=(y-y[:,0:1]*ratios)
    assert np.allclose(eratio,e-e[:,0:1]*ratios)
    jac=np.linalg.svd(res.jac,compute_uv=False)
    # Scalar-only mixing block, compared with precisely its own unmixed diagonal.
    h=p[1];r=HS[1]-h
    q=np.array([h,HS[1]])
    B=(q-r)*(q-r-1)/np.sqrt(12*h*(2*h-1))
    off=u[:,:2]@(B*np.array([fs[1,1],2.40]))
    diag1=h+2+u[:,:2]@M[slices['e20'],:2]
    diag2=HS[1]+u[:,:2]@np.array([2.40,7.68])
    diagonal=np.sort(np.c_[diag1,diag2])
    delta=np.hypot((diag1-diag2)/2,off)
    mixed=(diag1+diag2)[:,None]/2+np.outer(delta,[-1,1])
    true=scaled[:,idx(['e20','ep'])]
    info=dict(model=model+("6" if six else ""),Nmin=lo,Nmax=hi,shift=shift,sigma=p[0],epsilon=p[1],hc=hc,h0_17=hh,
        train=rms(e[use][:,tr]),fit_on_grid=rms(e[grid][:,tr]),hold=rms(e[grid][:,check]),
        **{l:rms(e[grid,slices[l]]) for l in HOLD+HARD},
        next_tr=rms(e[v][:,tr]),next_hold=rms(e[v][:,check]),next_s_unit=rms(eratio[v][:,check]),
        second=second,mix0=rms((diagonal-true)[grid]),mix1=rms((mixed-true)[grid]),max_off=max(abs(off[grid])),
        extra='+'.join(extra),hold_sigma_unit=rms(eratio[grid][:,check]),nrows=use.sum(),npar=len(p),cond=jac[0]/jac[-1],status=res.status,
        active=any(res.active_mask),maxu=np.max(abs(u[use])),coeff=json.dumps(co))
    det=[]
    for i in range(len(N)):
        for j,l in enumerate(TAGS):
            det.append(dict(N=N[i],h=H[i],level=l,participated=bool(use[i] and j in tr),observed=scaled[i,j],ratio_obs=ratios[i,j],ratio_pred=y[i,j]/y[i,0],predicted=y[i,j],resid=e[i,j],
                             energy_rescale=scale[i],ue=u[i,0],uep=u[i,1],u4=u[i,2],u2=u[i,3],u6=u[i,4] if six else 0.))
    mix=[dict(N=N[i],h=H[i],obs_low=true[i,0],obs_high=true[i,1],bare_low=diagonal[i,0],bare_high=diagonal[i,1],off=off[i],
              mix_low=mixed[i,0],mix_high=mixed[i,1]) for i in np.flatnonzero(grid)]
    return info,det,mix
