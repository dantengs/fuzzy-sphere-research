"""Replay the worst pseudo-unitarity path per size at 1.28 and 3.84.
Use Cauchy-Binet products of exterior matrices for the independent comparator."""
from sample import PLANS,system,ROOT,TIMES,weights
from kernels import exterior,OUT,np
import json

def replay(n,dt,pop,batch,steps):
    p,rep=system(n,dt)
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([ROOT,n,round(dt*10000),batch])))
    u=np.broadcast_to(np.eye(2*n,dtype=complex),(pop,2*n,2*n)).copy()
    a=np.ones(pop); jy=np.tile([1.,-1.],n)
    layers=[];parents=[]
    for l in range(1,steps+1):
        lay=p.layer(rng.standard_normal((pop,p.n_fields)))
        new=lay@u
        layers.append(lay)
        a1=abs(np.linalg.det(new[:,::2,::2]))**2
        inc=a1/a
        if l<steps:
            perm=rng.permutation(pop)
            cdf=np.cumsum(inc[perm])
            take=perm[np.searchsorted(cdf,(np.arange(pop)+rng.random())*(cdf[-1]/pop))]
            u=new[take]; a=a1[take]
            parents.append(take)
    err=np.max(abs((new.conj().transpose(0,2,1)*jy)@new-np.diag(jy)),axis=(1,2))
    j=int(err.argmax())
    fast=weights(new[[j]],rep)[0]/a1[j]
    seq=[layers[-1][j]]
    i=j
    for prev,lay in zip(parents[::-1],layers[-2::-1]):
        i=prev[i]
        seq.append(lay[i])
    maps,r,c,values=rep
    dim=len(maps[0][-1])
    total=np.eye(dim,dtype=complex)
    seq=seq[::-1]
    for pos in range(0,len(seq),4):
        piece=np.eye(2*n,dtype=complex)
        for lay in seq[pos:pos+4]: piece=lay@piece
        total=exterior(piece,maps)@total
        total/=np.max(abs(total))
    ix=np.where(np.all(maps[0][-1]==np.arange(0,2*n,2),axis=1))[0][0]
    total/=total[ix,ix]
    vals=[]
    for row in values:
        m=np.zeros((dim,dim),complex)
        m[r,c]=row
        vals.append(np.vdot(m,total@m@total.conj().T))
    ref=np.array([vals[0],(vals[1]+vals[2])/2,vals[3],vals[4]])
    return dict(batch=batch,row=j,max_unitarity_residual=float(err[j]),relative_to_guide_max_diff=float(np.max(abs(fast-ref))),norm_diff=float(np.max(abs(fast-ref))/np.max(abs(ref))))
if __name__=='__main__':
    tests=[]
    for phase,settings in PLANS.items():
        for n,dt,count,pop in settings:
            diag=np.stack([np.load(OUT/phase/f'n{n}_{b:03d}.npz')['diag'] for b in range(count)])
            for theta in (1.28,3.84):
                a=diag[:,TIMES.index(theta),2]
                rec=replay(n,dt,pop,int(a.argmax()),round(theta/dt))
                assert abs(a.max()-rec['max_unitarity_residual'])<1.e-12
                tests.append(dict(n=n,dt=dt,theta=theta,**rec))
                print(tests[-1],flush=True)
    (OUT/'stability.json').write_text(json.dumps(tests,indent=1),encoding='utf-8')
