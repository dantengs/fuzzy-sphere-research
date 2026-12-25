"""Reapply PP1 real symmetric training rule on all three listed singlet bases."""
from audit import *
def combined_se(x):
    return np.hypot(np.std(x[1:129],axis=0)*np.sqrt(127),np.std(x[129:],axis=0)*np.sqrt(255))

def solve(t,h,ix):
    t=t[:,:,ix][:,:,:,ix].real
    h=h[:,:,ix][:,:,:,ix].real
    t=(t+t.swapaxes(-1,-2))*.5
    dim=len(ix)
    state=np.full((129,dim),np.nan)
    vec=state.copy()
    reason=[]
    for i,s in enumerate(t):
        a,b=s[:2]
        if np.any(a.diagonal()<=0):
            reason.append('invalid_diagonal');continue
        scale=1/np.sqrt(a.diagonal())
        a=a*np.outer(scale,scale)
        b=b*np.outer(scale,scale)
        r=np.linalg.eigvalsh(a)
        if r[0]<=r[-1]*np.sqrt(np.finfo(float).eps):
            reason.append('invalid_metric');continue
        q,v=eigh(b,a)
        state[i]=q
        if q[-1]<=0 or q[-1]-q[-2]<=np.sqrt(np.finfo(float).eps)*q[-1]:
            reason.append('invalid_transfer');continue
        vec[i]=v[:,-1]*scale
        reason.append('ok')
    g=np.concatenate([np.einsum('ij,tjk,ik->it',vec,h[0],vec),
                      np.einsum('j,itjk,k->it',vec[0],h[1:],vec[0])])
    assert len(g)==385
    return g,vec,state,np.asarray(reason),np.linalg.eigvalsh(t[:,0])
def main(out):
    summary,windows,curves=[],[],[]
    for n in (8,12):
        z=load(n,384)
        train=assemble(get(z,z['train']))
        hold=assemble(get(z,z['hold']))
        assert len(z['train'])==128 and len(z['hold'])==256
        for i,name in ((2,'direct'),(3,'cross')):
            for label,ix in [('all',list(range(n//2))),('positive_k',list(range(1,n//2))),
                             ('legacy_basis',list(range(1,min(5,n//2))))]:
                g,vec,q,why,r=solve(train[i],hold[i],ix)
                tag=dict(N=n,method=name,basis=label,ks=' '.join(str(2*l) for l in ix))
                key=out/f'n{n}_{name}_{label}.npz'
                np.savez_compressed(key,curves=g,vec=vec,q=q,reason=why,eig=r,
                    train=z['train'],hold=z['hold'])
                v=fits(g)
                sv=combined_se(v)
                sg=combined_se(g)
                summary.append(dict(**tag,state=why[0],min_eig=r[0,0],min_eig_se=jk(r[:,0]),
                   failed_train_deletions=(why[1:]!='ok').sum(),lambda_max=q[0,-1],
                   lambda_min=q[0,0],bad_transfer_deletions=(((q[1:]<=0)|(q[1:]>=1)).any(-1)).sum(),
                   missing_windows=np.isnan(v[0]).sum(),missing_se=np.isnan(sv).sum(),
                   nonpositive_estimates=(v[0]<=0).sum(),early=v[0,0],early_se=sv[0],
                   late=v[0,-1],late_se=sv[-1]))
                for j in range(12):
                    windows.append(dict(**tag,j=j+1,mean=v[0,j],se=sv[j],min_snr=(g[0]/sg)[j+1:j+6].min(),
                       bad_train=np.isnan(v[1:129,j]).sum(),bad_hold=np.isnan(v[129:,j]).sum()))
                for j in range(17):
                    curves.append(dict(**tag,j=j,c=g[0,j],se=sg[j],snr=g[0,j]/sg[j]))
    for name,data in zip(['projection','projection_windows','projection_curves'],[summary,windows,curves]):
        write(out,name,data)
if __name__=='__main__':
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=False)
    main(out)
