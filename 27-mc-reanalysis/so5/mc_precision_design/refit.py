"""Fit the alternative model to noiseless, synthetic predictions on each design.
This estimates a squared separation, not power, p, Bayes factor or measured evidence.
"""
from forecast import *
angles.update(span=[11,13,14,16],control=[11,13,14,15,16])
schedule.update(pilot=[97,137,193,273,385],step=[97,193,385],more=[97,137,193,273,385,545,769])

def task(config):
    gi,true=config
    stress=('stress' in sys.argv)
    extra=('extra' in sys.argv)
    rg=np.random.default_rng(np.random.SeedSequence([20261220,gi,true]))
    original,w0=build(gi,true)
    other,guess=build(gi,1-true)
    if extra:
        other.lo[other.ind['omega']]=.2
    oldsigma=original.sigma.copy()
    js=np.arange(17-original.na,17)
    ns=[49,69,97,137,193,273,385,545,769,193]
    for f in (original,other):extend(f,ns)
    y=pred(original,w0)[0]
    yother=pred(other,guess)[0]
    if original.joint:
        assert np.allclose(original.whiten,other.whiten)
    assert y.min()>0 and y.max()<1
    idx={n:i for i,n in enumerate(ns[:-1])}
    runs=[]
    sols=[]
    oldx=guess.copy()
    # Record results regardless of design. No stochastic noise or target tuning.
    configs=[('base','edge',.001)]
    for label in ['repeat','single','bridge','two','ladder']:
        for tag in ['edge','wide','sparse','end']:
            if tag=='sparse' and gi==4:continue
            for precision in ([.002,.001,.0005] if tag in ('edge','wide') else [.001]):
                configs.append((label,tag,precision))
    for label in ['repeat','single','bridge','step','pilot','ladder','more']:
        for tag in ['end','span','edge','control']:
            for precision in ([.0005] if tag=='end' else [.002,.001,.0005]):
                key=(label,tag,precision)
                if key not in configs:configs.append(key)
    if stress or extra:
        configs=[('base','edge',.001),('repeat','span',.001),('single','span',.001),
             ('step','span',.001),('pilot','end',.0005),('pilot','edge',.001),
             ('pilot','span',.002),('pilot','span',.001),('pilot','span',.0005),
             ('pilot','control',.001),('pilot','control',.0005),
             ('ladder','edge',.001),('ladder','span',.001),('more','span',.001),
             ('more','control',.001),('more','control',.0005)]
        with (root/'trials.csv').open() as fp:
            previous={}
            for r in csv.DictReader(fp):
                if int(r['group'])!=gi or int(r['true_side'])!=true:continue
                key=(r['plan'],r['angles'],float(r['se']))
                if key not in previous or float(r['cost'])<previous[key][0]:
                    previous[key]=(float(r['cost']),np.array(json.loads(r['pars'])))
    for label,tag,se in configs:
        if extra and (label,tag) not in [('base','edge'),('pilot','control'),('more','control'),('pilot','span'),('pilot','edge'),('pilot','end')]:continue
        inv=np.zeros(y.shape)
        inv[:5]=1./oldsigma
        for n in schedule[label]:
            for j in angles[tag]:
                if j not in js:continue
                i=idx[n]
                k=j-js[0]
                inv[i,k]=np.hypot(inv[i,k],1./se)
        mask=inv.ravel()!=0
        # Repeated old observations add weights as independent, same mean.
        other.sigma=np.where(inv==0,1.,1./np.maximum(inv,1.e-50))
        other.target=y
        other.n=int(mask.sum())
        def folded(p,J):
            r,A=other.pack(p,J)
            return r[mask],A[mask,:]
        if extra:
            # Additional analytic background in observed Q (or g), profiled
            # independently per component with the full whitening matrix.
            design=[]
            for j in range(4 if other.joint else 1):
                mat=np.zeros_like(y)
                part=mat[...,j] if other.joint else mat
                part[:]=np.exp(-2*other.T)
                design.append(folded(y+mat,np.zeros(y.shape+(other.k,)))[0])
            mat=np.array(design).T
            basis=np.linalg.qr(mat,mode='reduced')[0]
        cached=[None,None]
        def evaluate(v):
            if cached[0] is not None and np.array_equal(v,cached[0]):return cached[1]
            o=pred(other,v)
            if o is None:
                return np.full(other.n,1.e8),np.zeros((other.n,other.k))
            cached[0]=v.copy()
            r,J=folded(o[0],o[1])
            if extra:
                r=r-basis@(basis.T@r)
                J=J-basis@(basis.T@J)
            cached[1]=r,J
            return cached[1]
        frozen=np.linalg.norm(folded(yother,np.zeros(y.shape+(other.k,)))[0])**2
        candidates=[guess,oldx]
        if label!='base':
            candidates.append(base_x)
        if not other.global_fit:
            if not other.real:
                if other.joint:specs=[(.015,.06),(.05,2.),(.03,10.)]
                else:specs=[(.035,.05),(.04,3.),(.01,12.)]
                for b,k in specs:
                    alt=guess.copy()
                    alt[other.ind['b']]=b
                    alt[other.ind['kappa']]=k
                    if pred(other,alt) is not None:candidates.append(alt)
            else:
                for h in [-2.,0.,2.]:
                    alt=guess.copy()
                    alt[other.ind['h']]=h
                    if pred(other,alt) is not None:candidates.append(alt)
        else:
            for value in ([.07,.15] if not other.real else [0.,1.]):
                alt=guess.copy()
                alt[other.ind['gi' if not other.real else 'b1']]=value
                if pred(other,alt) is not None:candidates.append(alt)
        if stress or extra:
            center=previous[label,tag,se][1]
            candidates.extend([center,previous['pilot','span',.001][1],previous['more','control',.0005][1]])
            for i in range(18 if stress else 7):
                x=(guess if i%2 else center).copy()
                span=other.hi-other.lo
                x+=rg.normal(size=x.size)*span*[.002,.01,.035][i%3]
                if not other.real and not other.global_fit and i%3==2:
                    x[other.ind['kappa']]=np.exp(rg.uniform(np.log(.05),np.log(20)))
                    x[other.ind['b']]=np.exp(rg.uniform(np.log(.008),np.log(.1)))
                if i%4==1:x[other.ind['omega']]=rg.uniform(1.,4.)
                x=np.clip(x,other.lo+1.e-9,other.hi-1.e-9)
                if pred(other,x) is not None:candidates.append(x)
        best=None
        failed=0
        for ii,x0 in enumerate(candidates):
            fit=least_squares(lambda v:evaluate(v)[0],x0,jac=lambda v:evaluate(v)[1],
                    method='trf',bounds=(other.lo,other.hi),max_nfev=700,
                    x_scale='jac',ftol=1.e-9,xtol=1.e-9,gtol=1.e-9)
            score=2*float(fit.cost)
            sols.append(dict(group=gi,true_side=true,plan=label,angles=tag,se=se,trial=ii,
                       status=fit.status,nfev=fit.nfev,cost=score,pars=json.dumps(fit.x.tolist())))
            if not fit.success:failed+=1
            if score<1.e12 and (best is None or score<best[0]):
                best=(score,fit)
        loss,sol=best
        assert loss<frozen+1.e-6
        oldx=sol.x.copy()
        if label=='base':
            base_x=oldx.copy()
            baseline=loss
        oth=pred(other,oldx)[0]
        coeff=None
        phys=oth.copy()
        if extra:
            residual=folded(oth,np.zeros(y.shape+(other.k,)))[0]
            coeff=np.linalg.lstsq(mat,-residual,rcond=None)[0]
            delta=np.exp(-2*other.T)
            phys+=delta[:,:,None]*coeff if other.joint else delta*coeff[0]
            rr=folded(phys,np.zeros(y.shape+(other.k,)))[0]
            assert abs(rr@rr-loss)<1.e-5
        err=np.max(abs(oth-independent(other,oldx))) if label in ('base','ladder') and tag=='edge' and se==.001 else np.nan
        if np.isfinite(err):assert err<2.e-6
        runs.append(dict(group=gi,block=groups[gi][0],panel=groups[gi][1],truth='real' if true==0 else 'slow',
             plan=label,angles=tag,se=se,simulated_n=other.n,unprofiled=frozen,profiled=loss,
             gain=loss-baseline,status=sol.status,active=int(np.count_nonzero(sol.active_mask)),
             below_0_or_above_1=int(np.any((phys.ravel()[mask]<0)|(phys.ravel()[mask]>1))),
             extra_coeff='' if coeff is None else json.dumps(coeff.tolist()),
             failed_starts=failed,starts=len(candidates),ode_error=err))
    return runs,sols

if __name__=='__main__':
    allrows=[]
    sols=[]
    with ProcessPoolExecutor(max_workers=6) as pool:
        for r,s in pool.map(task,[(g,side) for g in range(len(groups)) for side in [0,1]]):
            print(r[0]['group'],r[0]['truth'],len(r),'best nonconverged',sum(z['status']<=0 for z in r),flush=True)
            allrows+=r
            sols+=s
    pref='stress_' if 'stress' in sys.argv else ('extra_' if 'extra' in sys.argv else '')
    fileout(pref+'sensitivity.csv',allrows)
    fileout(pref+'trials.csv',sols)

