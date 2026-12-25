"""Exploratory chain bootstrap for mode instability. Never replaces a failed GEVP."""
from pathlib import Path
import json,sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import eigh
from verify import verify
D=Path(__file__).resolve().parent
NBOOT=4096

def vector(c,i,j):
    a,b=c[[i,j]]
    a,b=(a+a.T.conj())/2,(b+b.T.conj())/2
    d=np.diag(a).real
    if np.any(d<=0):
        return None,'nonpositive_diagonal'
    eig=np.linalg.eigvalsh(a/np.sqrt(d[:,None]*d[None,:]))
    if eig[0]<=64*np.finfo(float).eps*eig[-1]:
        return None,'indefinite_or_singular'
    values,v=eigh(b,a)
    if values[1]<=0 or values[1]-values[0]<=64*np.finfo(float).eps*max(abs(values)):
        return None,'mode'
    return v[:,-1],'solved'

def fits(x,t,bounds):
    mask=(t>=bounds[0]-1e-10)&(t<=bounds[1]+1e-10)
    u=t[mask]-t[mask].mean()
    z=x[:,mask].real
    ok=np.isfinite(z).all(axis=1)&(z>0).all(axis=1)
    v=np.full(len(x),np.nan)
    v[ok]=np.log(z[ok])@(-u/(u@u))
    v[v<=0]=np.nan
    return v

def summarize(a):
    valid=a[np.isfinite(a)]
    return dict(valid=len(valid),invalid=len(a)-len(valid),
                conditional_quantiles=np.quantile(valid,[.025,.16,.5,.84,.975]).tolist() if len(valid) else None)

def compute(n):
    qa=verify(n)
    cfg=json.loads((D/f'n{n}.json').read_text())
    seed=2026121250+n
    rng=np.random.default_rng(seed)
    t=np.arange(len(cfg['config']['pairs'])//4)*cfg['config']['dt']
    i,j=[int(round(cfg[k]/cfg['config']['dt'])) for k in ('t0','td')]
    windows={'original':np.array(cfg['window']),'delayed':np.array(cfg['window'])+cfg['shift']}
    obj=dict(seed=seed,n=n,replicates=NBOOT,sha256=qa['sha256'],quantiles=[.025,.16,.5,.84,.975],
             method='Fixed split. Independent bootstrap of whole training and validation chains. '
                    'Same draws for both windows and all channels. Quantiles conditional on valid fits.',channels={})
    with np.load(D/f'new{n}.npz',allow_pickle=False) as raw:
        train=raw['id']%3==0
        groups=[]
        for mask in (train,~train):
            k=mask.sum()
            a=rng.multinomial(k,np.full(k,1/k),size=NBOOT)
            a=np.vstack([np.ones(k),a])
            a/= (a @ raw['weight'][mask].sum(axis=1))[:,None]
            groups.append((mask,a))
        for key in ('phi_perp','dJ','tensor_T','dT'):
            x=raw[key].sum(axis=1)
            a,b=[(draws@x[mask].reshape(mask.sum(),-1)).reshape(len(draws),len(t),2,2)
                 for mask,draws in groups]
            v=np.full((len(a),2),np.nan+0j)
            reasons={}
            for k,c in enumerate(a):
                vec,reason=vector(c,i,j)
                if k:
                    reasons[reason]=reasons.get(reason,0)+1
                if vec is not None:
                    v[k]=vec
            opt=np.einsum('bi,btij,bj->bt',v.conj(),b,v)
            curves={'baseline':b[:,:,0,0],'optimized':opt}
            ch=dict(training=reasons,central={},fits={})
            for label,bounds in windows.items():
                values={name:fits(y,t,bounds) for name,y in curves.items()}
                values['paired']=values['optimized']-values['baseline']
                ch['central'][label]={k:float(x[0]) if np.isfinite(x[0]) else None for k,x in values.items()}
                ch['fits'][label]={k:summarize(x[1:]) for k,x in values.items()}
            obj['channels'][key]=ch
            print(n,key,reasons,ch['fits']['original']['optimized'])
    (D/f'resample{n}.json').write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    for n in sys.argv[1:]:compute(int(n))
