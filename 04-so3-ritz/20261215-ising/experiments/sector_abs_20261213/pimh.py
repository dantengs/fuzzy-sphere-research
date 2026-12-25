"""Fresh independent particle-MH cross-check for the phase-quenched measures.
Each parallel stream proposes a new SMC population. Its terminal index is
selected from the absolute-weight correction before the evidence-ratio MH step.
Proposals are shared between times and sectors, not between chains.
"""
import multiprocessing as mp
import time
from kernels import OUT,np,KEYS,weights,QuadratureStrang2,representation,G
ROOT2=2026121363
DT=.04
# N, layers measured, chains, burn-in, kept, population size
PLAN=[(3,(8,16,32,48),24,64,384,12),(4,(16,32),24,64,384,12),(5,(16,32),16,48,192,8)]

def simulate(task):
    n,ls,nchain,burn,keep,pop,chain=task
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([ROOT2,n,chain])))
    p=QuadratureStrang2(n,G,DT,backend='numba')
    rep=representation(n)
    out=[]
    # Batch independent proposals to reduce Python overhead.
    groups=16
    for _ in range((burn+keep)//groups):
        u=np.broadcast_to(np.eye(2*n,dtype=complex),(groups,pop,2*n,2*n)).copy()
        a=np.ones((groups,pop))
        scale=np.ones(groups)
        seq=[]
        for t in range(1,max(ls)+1):
            layer=p.layer(rng.standard_normal((pop*groups,p.n_fields))).reshape(u.shape)
            prop=layer@u
            a1=abs(np.linalg.det(prop[:,:,::2,::2]))**2
            inc=a1/a
            if t in ls:
                val=weights(prop.reshape(-1,2*n,2*n),rep)[:,:3].reshape(groups,pop,3)
                ratio=val/a[:,:,None]
                evidence=scale[:,None]*np.mean(abs(ratio),axis=1)
                cdf=np.cumsum(abs(ratio),axis=1)
                pick=np.sum(cdf<rng.random((groups,1,3))*cdf[:, -1:,:],axis=1)
                w=val[np.arange(groups)[:,None],pick,np.arange(3)]
                logw=np.log(abs(w))
                ph=w/abs(w)
                rb=np.mean(ratio,axis=1)*scale[:,None]/evidence
                seq.append(np.stack((evidence,ph.real,logw,rb.real,ph.imag),axis=-1))
            if t<max(ls):
                scale*=inc.mean(axis=1)
                perm=np.argsort(rng.random((groups,pop)),axis=1)
                cdf=np.cumsum(np.take_along_axis(inc,perm,axis=1),axis=1)
                q=(np.arange(pop)[None,:]+rng.random((groups,1)))*cdf[:,-1:]/pop
                pos=np.sum(cdf[:,:,None]<q[:,None,:],axis=1)
                take=np.take_along_axis(perm,pos,axis=1)
                u=prop[np.arange(groups)[:,None],take]
                a=a1[np.arange(groups)[:,None],take]
        out.append(np.stack(seq,axis=1))
    proposals=np.concatenate(out,axis=0)
    assert np.all(np.isfinite(proposals)) and np.all(proposals[...,0]>0)
    hist=[]
    saved=proposals[0]
    for i,row in enumerate(proposals):
        acc=row[...,0]>=rng.random(row[...,0].shape)*saved[...,0]
        saved=np.where(acc[:,:,None],row,saved)
        hist.append(np.concatenate((saved,acc[:,:,None]),axis=-1))
    dest=OUT/'pimh'
    np.savez_compressed(dest/f'n{n}_{chain:03d}.npz',proposals=proposals,states=np.stack(hist),
        seed=ROOT2,idx=chain,n=n,layers=ls,dt=DT,pop=pop,keys=KEYS[:3],burn=burn,keep=keep,
        columns=['abs_evidence','Re_phase','log_abs_w','conditional_phase_real','Im_phase','accept'])
    return n,chain
if __name__=='__main__':
    (OUT/'pimh').mkdir(exist_ok=True)
    jobs=[(*setting,j) for j in range(24) for setting in PLAN if j<setting[2]]
    t=time.perf_counter()
    with mp.get_context('spawn').Pool(8) as pool:
        for i,res in enumerate(pool.imap_unordered(simulate,jobs),1):
            if i%8==0:print(i,res,round(time.perf_counter()-t,1),flush=True)
