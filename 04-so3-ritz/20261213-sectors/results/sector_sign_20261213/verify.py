"""Separate full Fock-minor check and a second size for the sign audit."""
from audit import np, QuadratureStrang2, OUT, DT, reference, project, minors, SEED, hashlib, json
from pathlib import Path

def full_fock(n,b,u):
    # Lift one spin block to the two-spin one-body matrix, then take full 2N-particle minors.
    z=np.zeros((4*n,4*n),complex)
    for i in range(2):
        for j in range(2):
            for spin in (0,2):
                z[spin+i::4,spin+j::4]=u[i::2,j::2]
    occ=np.array([[i for i in range(4*n) if st>>i&1] for st in b])
    return np.linalg.det(z[occ[:,None,:,None],occ[None,:,None,:]])/np.linalg.det(u)

def main():
    a=json.loads((OUT/'audit.json').read_text())
    data=np.load(OUT/'prior_weights.npz')
    labels=data['columns'].tolist()
    raw=data['data']
    n=3
    b,v,meta=reference(n,1.)
    p=QuadratureStrang2(n,1.,DT,backend='numpy')
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([SEED,0])))
    u=np.broadcast_to(np.eye(2*n),(64,2*n,2*n))
    worst=0.
    for i in range(48):
        u=p.layer(rng.standard_normal((64,p.n_fields)))@u
        if (i+1)%16: continue
        sel=raw[(raw[:,0].real==i+1)&(raw[:,1].real==0)]
        for j in range(3):
            full=full_fock(n,b,u[j])
            split=minors(b,n,u[[j]])[0]
            err=np.max(abs(split-full))/max(1,np.max(abs(full)))
            worst=max(worst,err)
            for name,vec in v.items():
                val=np.trace(vec.T@full@vec)/vec.shape[1]
                err=abs(val-sel[j,labels.index(name)])/abs(sel[j,labels.index('plus')])
                worst=max(worst,err)
    assert worst<1.e-9
    for step,d in a['prior'].items():
        x=raw[raw[:,0].real==int(step)]
        for key,r in d.items():
            y=x[:,labels.index(key)]/x[:,labels.index('plus')]
            assert np.sum(y.real< -1.e-9)==r['negative_real']
    n=4
    b,v,meta=reference(n,1.)
    p=QuadratureStrang2(n,1.,DT,backend='numpy')
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([SEED,4,32])))
    u=np.broadcast_to(np.eye(2*n),(32,2*n,2*n))
    for _ in range(32):
        u=p.layer(rng.standard_normal((32,p.n_fields)))@u
    z=project(b,n,v,u)
    ratios={key:(s/z['plus']).real.tolist() for key,s in z.items()}
    j=int(np.argmin(ratios['S']))
    full=full_fock(n,b,u[j])
    assert np.max(abs(full-minors(b,n,u[[j]])[0]))<1e-9*max(1,np.max(abs(full)))
    assert (v['S'].T@full@v['S'])[0,0].real<0.
    summary=dict(max_crosscheck_error_n3=float(worst),second_size_n=n,
       seed=[SEED,4,32],steps=32,dt=DT,g=1.,states=meta,weights_relative_to_plus=ratios,
       sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in (Path(__file__),OUT/'audit.json',OUT/'prior_weights.npz')})
    (OUT/'verified.json').write_text(json.dumps(summary,indent=1,allow_nan=False),encoding='utf-8')
    print('relative residual',worst,'N4 negatives / 32:',{k:sum(x< -1e-9 for x in w) for k,w in ratios.items()})
if __name__=='__main__':
    main()
