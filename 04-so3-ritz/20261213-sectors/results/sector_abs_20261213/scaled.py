"""Additional equal-population scan at common length and common length / sqrt(N)."""
import sample, time, multiprocessing as mp, os, sys
from kernels import OUT, np, KEYS
ROOT3=2026121364
COUNT,POP,DT=128,128,.04
BASE=(.48,.64,.8)
def scaled(n):
    return tuple(round(round(t*(n/3.)**.5/DT)*DT,6) for t in BASE)
def grid(n):
    return tuple(sorted(set(BASE+scaled(n))))
def run(job):
    n,i=job
    sample.ROOT=ROOT3
    sample.TIMES=grid(n)
    spec,est,diag=sample.runjob((n,DT,POP,i))
    dest=OUT/'scaled'/f'n{n}_{i:03d}.npz'
    tmp=dest.with_suffix('.part.npz')
    np.savez(tmp,seed=ROOT3,spec=spec,keys=KEYS,theta=sample.TIMES,est=est,diag=diag)
    os.replace(tmp,dest)
    return job
def stat():
    from analyse import ratio,se,store
    import json
    energy=json.loads((OUT/'boundaries.json').read_text())
    rows=[]
    for n in (3,4,5):
        data=[]
        for i in range(COUNT):
            with np.load(OUT/'scaled'/f'n{n}_{i:03d}.npz') as f:
                assert tuple(f['spec'])==(n,DT,POP,i) and f['seed']==ROOT3 and tuple(f['keys'])==KEYS and tuple(f['theta'])==grid(n)
                data.append(f['est'])
        data=np.stack(data)
        assert np.isfinite(data).all()
        sample.ROOT=ROOT3
        sample.TIMES=grid(n)
        assert np.array_equal(sample.runjob((n,DT,POP,0))[1],data[0])
        for k,t in enumerate(grid(n)):
            for j,key in enumerate(KEYS[:3]):
                x,xi,y,y2,ym,yn=data[:,k,j,:].T
                mu,e=ratio(x,y)
                assert abs(1-2*yn.sum()/y.sum()-mu)<1.e-8
                ess=y.sum()**2/(y@y)
                gap=energy[str(n)][key]['E']-energy[str(n)]['vacuum']['E']
                rows.append(dict(n=n,g=1.,theta=t,sector=key,common_theta=t if t in BASE else '',
                    scaled_base_theta=BASE[scaled(n).index(t)] if t in scaled(n) else '',
                    theta_div_sqrt_n=t/np.sqrt(n),dt=DT,groups=COUNT,pop=POP,sign=mu,se=e,snr=abs(mu)/e,
                    signed_numerator_snr=x.mean()/se(x),effective_groups=ess,max_group_fraction=y.max()/y.sum(),
                    weights='ok' if ess>=COUNT/2 and y.max()/y.sum()<=.10 else 'weak_weights',
                    theta_times_ed_gap=t*gap,imag=xi.sum()/y.sum()))
    store('scaled.csv',rows)
    for r in rows:
        print(r['n'],r['theta'],r['sector'],*(round(r[k],4) for k in ('sign','se','snr','signed_numerator_snr','theta_times_ed_gap')),r['weights'])
if __name__=='__main__':
    if 'analyse' not in sys.argv:
        t0=time.perf_counter()
        (OUT/'scaled').mkdir(exist_ok=True)
        print([grid(n) for n in [3,4,5]],flush=True)
        jobs=[(n,i) for i in range(COUNT) for n in (5,4,3)]
        with mp.get_context("spawn").Pool(8) as pool:
            for i,res in enumerate(pool.imap_unordered(run,jobs),1):
                if i%48==0:print(i,res,round(time.perf_counter()-t0,1),flush=True)
    stat()
