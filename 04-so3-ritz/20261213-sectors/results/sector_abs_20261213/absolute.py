"""Direct Metropolis cross-check of the three |w| ensembles. Independent of SMC."""
from kernels import OUT,G,KEYS,weights,QuadratureStrang2,representation,np
import time,sys,multiprocessing as mp
SEED=2026121362
DT=.04
PLAN={3:((8,16,32,48),48,160,512),4:((16,32),32,160,384)}
def check(job):
    n,l=job
    _,chains,burn,keep=PLAN[n]
    p=QuadratureStrang2(n,G,DT,backend='numba')
    rep=representation(n)
    # Two independent initialization groups, common PRNG stream with disjoint draws.
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([SEED,n,l])))
    count=3*chains
    idx=np.arange(count)
    sectors=idx//chains
    identity=np.eye(2*n,dtype=complex)
    u=np.broadcast_to(identity,(count,l,2*n,2*n)).copy()
    mask=idx%2==1
    u[mask]=p.layer(rng.normal(size=(mask.sum()*l,p.n_fields))).reshape(-1,l,2*n,2*n)
    def value(y):
        b=y[:,0]
        for t in range(1,l):
            b=y[:,t]@b
        z=weights(b,rep)[idx,sectors]
        if not np.isfinite(z).all(): raise ArithmeticError('nonfinite')
        return z
    z=value(u)
    series=[]
    for t in range(burn+keep):
        # Independence draws of a contiguous block from the prior with circular start.
        # Block lengths are scheduled independently of chain state. Gaussian density cancels.
        length= l if t%16==0 else max(1,round(l*.20))
        slices=(rng.integers(0,l,size=(count,1))+np.arange(length))%l
        y=u.copy()
        y[idx[:,None],slices]=p.layer(rng.normal(size=(count*length,p.n_fields))).reshape(count,length,2*n,2*n)
        zy=value(y)
        acc=rng.random(count)*abs(z)<abs(zy)
        u[acc]=y[acc]
        z[acc]=zy[acc]
        series.append(np.stack([z.real/abs(z),z.imag/abs(z),np.log(abs(z)),acc],axis=-1))
    a=np.stack(series).reshape(-1,3,chains,4)
    np.savez_compressed(OUT/f'abs_n{n}_l{l}.npz',history=a,seed=SEED,n=n,dt=DT,l=l,burn=burn,keep=keep,
                        keys=KEYS[:3],init='even zero, odd prior',order=['RePhase','ImPhase','log_modulus','accept'])
    return n,l,a[burn:,:,:,0].mean(axis=(0,2)),a[burn:,:,:,3].mean(axis=(0,2))
if __name__=='__main__':
    t=time.perf_counter()
    jobs=[(n,l) for n in (4,3) for l in PLAN[n][0]]
    with mp.get_context('spawn').Pool(3) as pool:
        for rec in pool.imap_unordered(check,jobs):
            print(rec,round(time.perf_counter()-t,1),flush=True)
