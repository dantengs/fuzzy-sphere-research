"""Third independent sample after seeing the T difference at theta=0.8, N=5.
All three sectors at .64, .80, .84. Fixed 192 by 128 with a new root.
"""
import sample, time, multiprocessing as mp, os, sys,csv
from kernels import OUT, np, KEYS
ROOT=2026121365
COUNT,POP,DT=192,128,.04
TIMES=(.64,.80,.84)
def run(i):
    sample.ROOT=ROOT
    sample.TIMES=TIMES
    spec,est,diag=sample.runjob((5,DT,POP,i))
    dest=OUT/'repeat5'/f'n5_{i:03d}.npz'
    tmp=dest.with_suffix('.part.npz')
    np.savez(tmp,seed=ROOT,spec=spec,keys=KEYS,theta=TIMES,est=est,diag=diag)
    os.replace(tmp,dest)
    return i
def stat():
    from analyse import ratio,se,store,comp
    sets=[]
    for tag,seed,count,pop in [('main',2026121361,96,80),('scaled',2026121364,128,128),('repeat5',ROOT,COUNT,POP)]:
        data=[]
        for i in range(count):
            with np.load(OUT/tag/f'n5_{i:03d}.npz') as f:
                assert tuple(f['spec'])==(5,DT,pop,i) and f['seed']==seed and tuple(f['keys'])==KEYS
                if tag=='repeat5':assert tuple(f['theta'])==TIMES
                grid=tuple(f['theta'])
                data.append(f['est'])
        data=np.stack(data)
        assert np.isfinite(data).all()
        sets.append((tag,grid,data))
    sample.ROOT=ROOT
    sample.TIMES=TIMES
    assert np.array_equal(sample.runjob((5,DT,POP,0))[1],data[0])
    rows=[]
    for t in TIMES:
        for j,key in enumerate(KEYS[:3]):
            for tag,grid,obs in sets:
                if t not in grid:continue
                x,xi,y,y2,ym,yn=obs[:,grid.index(t),j,:].T
                mu,e=ratio(x,y)
                assert abs(1-2*yn.sum()/y.sum()-mu)<1.e-8
                ess=y.sum()**2/(y@y)
                rows.append(dict(sample=tag,n=5,g=1.,theta=t,sector=key,groups=len(y),sign=mu,se=e,snr=abs(mu)/e,
                  signed_numerator_snr=x.mean()/se(x),effective_groups=ess,max_group_fraction=y.max()/y.sum(),
                  weights='ok' if ess>=len(y)/2 and y.max()/y.sum()<=.10 else 'weak_weights'))
    store('repeat5.csv',rows)
    for r in rows:
        print(r['sample'],r['theta'],r['sector'],*(round(r[k],4) for k in ('sign','se','snr','signed_numerator_snr','effective_groups')),r['weights'])
if __name__=='__main__':
    if 'analyse' not in sys.argv:
        t0=time.perf_counter()
        (OUT/'repeat5').mkdir(exist_ok=True)
        with mp.get_context("spawn").Pool(8) as pool:
            for i,res in enumerate(pool.imap_unordered(run,range(COUNT)),1):
                if i%48==0:print(i,res,round(time.perf_counter()-t0,1),flush=True)
    stat()
