"""Sequential importance sampling of |w_s| with shared guide and endpoint correction.
Run 'python -B sample.py main' or 'python -B sample.py half'."""
from kernels import OUT, G, ROOT, KEYS, TIMES, QuadratureStrang2, weights, representation, np
import sys,time,multiprocessing as mp,os
from functools import lru_cache
PLANS={'main':[(3,0.04,128,256),(4,0.04,128,192),(5,0.04,96,80)],
       'half':[(3,0.02,64,128),(4,0.02,64,96)]}
@lru_cache(None)
def system(n,dt):
    return QuadratureStrang2(n,G,dt,backend='numba'),representation(n)
def runjob(spec):
    n,dt,pop,batch=spec
    p,rep=system(n,dt)
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([ROOT,n,round(dt*10000),batch])))
    u=np.broadcast_to(np.eye(2*n,dtype=complex),(pop,2*n,2*n)).copy()
    anc=np.arange(pop)
    a=np.ones(pop)
    scale=1.
    jy=np.tile([1.,-1.],n)
    records=[]
    diagnostics=[]
    steps=[round(x/dt) for x in TIMES]
    for l in range(1,steps[-1]+1):
        new=p.layer(rng.standard_normal((pop,p.n_fields)))@u
        a1=abs(np.linalg.det(new[:,::2,::2]))**2
        ratio=a1/a
        if not np.all(np.isfinite(ratio)) or np.min(ratio)<=0: raise ArithmeticError(spec)
        if l in steps:
            # Importance factors before resampling.  ratio * w/a1 = w/a.
            w=weights(new,rep)
            x=scale*w/a[:,None]
            y=abs(x)
            # First 4 columns retain numerator, denominator and second moments.
            den=y.sum(axis=0)
            rec=np.stack((x.real.mean(0),x.imag.mean(0),y.mean(0),(y*y).mean(0),y.max(0),
                          np.sum(y*(x.real<0),axis=0)/pop),axis=-1)
            err=np.max(abs((new.conj().transpose(0,2,1)*jy)@new-np.diag(jy)))
            imag=np.max(abs(x.imag),axis=0)*pop/den
            if np.max(imag)>1.e-5 or np.any(~np.isfinite(rec)) or np.min(den)<=0:raise ArithmeticError((l,spec,err,imag))
            records.append(rec)
            diagnostics.append([scale*ratio.mean(),np.unique(anc).size,err,np.max(imag),np.sum(ratio)**2/(ratio@ratio)])
        scale*=ratio.mean()
        # Systematic resampling after a fresh random permutation; preserve group normalizer.
        if l<steps[-1]:
            perm=rng.permutation(pop)
            cdf=np.cumsum(ratio[perm])
            take=perm[np.searchsorted(cdf,(np.arange(pop)+rng.random())*(cdf[-1]/pop))]
            u=new[take]; a=a1[take]; anc=anc[take]
    return spec,np.stack(records),np.array(diagnostics)
def main(phase):
    configs=PLANS[phase]
    jobs=[(n,dt,pop,j) for j in range(max(c[2] for c in configs)) for n,dt,groups,pop in configs if j<groups]
    dest=OUT/phase
    dest.mkdir(exist_ok=True)
    remaining=[]
    for spec in jobs:
        fp=dest/f'n{spec[0]}_{spec[-1]:03d}.npz'
        if not fp.exists():remaining.append(spec)
        else:
            with np.load(fp) as f:
                assert np.array_equal(f['spec'],spec) and f['seed']==ROOT and tuple(f['keys'])==KEYS and tuple(f['theta'])==TIMES
    t=time.perf_counter()
    with mp.get_context("spawn").Pool(min(9,len(remaining) or 1)) as pool:
        for k,(spec,r,d) in enumerate(pool.imap_unordered(runjob,remaining),1):
            fp=dest/f'n{spec[0]}_{spec[-1]:03d}.npz'
            tmp=fp.with_suffix(".part.npz")
            np.savez(tmp,seed=ROOT,spec=spec,keys=KEYS,theta=TIMES,est=r,diag=d)
            os.replace(tmp,fp)
            if k%24==0 or k==len(remaining): print(phase,k,len(remaining),round(time.perf_counter()-t,2),flush=True)
    for n,dt,count,pop in configs:
        spec,r,d=runjob((n,dt,pop,0))
        f=np.load(dest/f'n{n}_000.npz')
        if not np.array_equal(r,f['est']) or not np.array_equal(d,f['diag']):raise ArithmeticError("replay failed")
        print('replay',spec,flush=True)
if __name__=='__main__':
    main(sys.argv[1])
