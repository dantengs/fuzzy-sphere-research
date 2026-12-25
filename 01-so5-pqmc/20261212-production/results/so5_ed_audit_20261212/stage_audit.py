"""Independent read-only reanalysis of the four Stage-1 archives, emitting only ensemble diagnostics."""
import hashlib, json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh

root = Path('/nfs/work/researcher/DQCP_PQMC_20261211_so5_v2/campaigns/stage1_ed_closure_20261211/points')
channels = ('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT')
def sums(x):
    t=x.sum(axis=0,keepdims=True)
    return np.concatenate((t,t-x))
def jk(x,strat=False):
    sets=np.split(x[1:],2) if strat else [x[1:]]
    return [float(x[0]),float(np.sqrt(sum((len(v)-1)*np.var(v) for v in sets)))]
def fit(t,curve,window):
    idx=(t>=window[0]-1e-9)&(t<=window[1]+1e-9)
    u=t[idx]-np.mean(t[idx])
    assert np.min(curve[:,idx])>0
    return -np.log(curve[:,idx])@u/(u@u)

def connected(arr,sl,p):
    pairs=np.array(p['pairs'])
    i,j=np.unique(pairs,return_inverse=True)[1].reshape(-1,2).T
    k=p['primary_ir_indices']
    early=arr['one_numerator'][sl][:,i][:,:,k]
    late=arr['late_one_numerator'][sl][:,j][:,:,k]
    double=arr['two_numerator'][sl][:,:,k][:,:,:,k]
    w=arr['weight_numerator'][sl]
    den=sums(w)[:,None,None,None]
    same=sums(late[:,:,:,None]*early[:,:,None,:])
    sub=(sums(late)[:,:,:,None]*sums(early)[:,:,None,:]-same)/(den**2-sums(w*w)[:,None,None,None])
    mat=sums(double)/den-sub
    lags=np.diff(pairs,axis=1).ravel()
    return np.stack([mat[:,lags==a].mean(axis=1) for a in p['lags']],axis=1)

def singlet(train,valid,t,p,J,swap=False):
    # Direct generalized Hermitian solve, with no metric truncation on these data.
    a,b=[np.argmin(abs(t-p[k])) for k in ('training_t0','training_td')]
    sym=lambda x:(x+x.conj().T)*0.5
    X=np.array([eigh(sym(m[b]),sym(m[a]))[1][:,-1] for m in train])
    curves=np.concatenate((np.einsum('ci,tij,cj->ct',X.conj(),valid[0],X),
                           np.einsum('i,ctij,j->ct',X[0].conj(),valid[1:],X[0])))
    vals=fit(t,curves.real,p['singlet_fit_window'])
    if swap:
        J=np.r_[J[0],J[len(X):],J[1:len(X)]]
    return dict(E_S=jk(vals,True),DeltaS_J=jk(2*vals/J,True))

def check(n,arm):
    tag='N%d_g1.0'%n
    manifest=root/tag/(tag+'_'+arm+'.json')
    d=json.loads(manifest.read_bytes())
    p=d['plan']
    obs=list(channels)+['energy','m2','S_L']
    acc=['weight_numerator','two_numerator','one_numerator','late_one_numerator']+['channel_'+k for k in obs]
    parts=[]
    for f in d['checkpoint_files']:
        path=Path(f['path'])
        assert root in path.parents
        h=hashlib.sha256()
        with path.open('rb') as fp:
            for buf in iter(lambda:fp.read(2**22),b''): h.update(buf)
        assert h.hexdigest()==f['sha256']
        with np.load(path,allow_pickle=False) as z:
            assert z['chain_ids'].tolist()==f['chain_ids']
            parts.append({k:sum(z['B%d_'%b+k] for b in (1,2,3)) for k in acc})
            for k in ('weight','energy','m2'):
                parts[-1]['series_'+k]=z['series_'+k].real
    ids=sum([x['chain_ids'] for x in d['checkpoint_files']],[])
    assert ids==d['completed_chain_ids']==list(range(len(ids)))
    arr={k:np.concatenate([x[k] for x in parts]) for k in parts[0]}
    t=np.array(p['taus'])
    lags=np.diff(p['pairs'],axis=1).ravel()
    w=arr['weight_numerator']
    sw=arr['series_weight']
    assert np.allclose(sw.sum(axis=1),w,rtol=1e-13,atol=1e-10)
    out=dict(N=n,arm=arm,manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest(),
             chains=len(w),planned=len(d['planned_chain_ids']),estimates={},late={},top_measurement={},top_chain={})
    for k in ('energy','m2'):
        data=arr['channel_'+k].real
        raw=arr['series_'+k]
        assert np.allclose(data,(sw*raw).sum(axis=1),atol=1e-8,rtol=1e-11)
        x=sums(data)/sums(w)
        out['estimates'][k]=jk(x)
        influence=(raw-x[0])*sw
        out['top_measurement'][k]=float((influence**2).max()/(influence**2).sum())
        u=(x[1:]-x[1:].mean())**2
        out['top_chain'][k]=float(u.max()/u.sum())
    st=sums(arr['channel_S_L'].real)
    out['estimates']['S1/S0']=jk(st[:,1]/st[:,0])
    for k in channels:
        v=arr['channel_'+k].real
        c=sums(np.stack([v[:,lags==a].mean(axis=1) for a in p['lags']],axis=1))/sums(w)[:,None]
        x=fit(t,c,p['multiplet_fit_window'])
        if k=='current_J': J=x
        out['estimates'][k]=jk(x)
        u=(x[1:]-x[1:].mean())**2
        out['top_chain'][k]=float(u.max()/u.sum())
        wh=[.48,.8] if n==8 else [.60,1.]
        if (c[:,t>=wh[0]-1e-9]>0).all():
            y=fit(t,c,wh)
            out['late'][k]=dict(estimate=jk(y),shift=jk(y-x))
    tr,va=[connected(arr,sl,p) for sl in np.split(np.arange(len(w)),2)]
    out['estimates'].update(singlet(tr,va,t,p,J))
    out['swapped']=singlet(va,tr,t,p,J,True)
    if arm=='main':
        q=4 if n==8 else 2
        out['benchmark_overlap']={k:float(arr['channel_'+k][:q].real.sum()/w[:q].sum()) for k in ['energy','m2']}
    return out
if __name__=='__main__':
    for n,arm in [(8,'main'),(12,'main'),(12,'init_zeros'),(12,'theta_deep')]:
        print(json.dumps(check(n,arm),allow_nan=False),flush=True)

