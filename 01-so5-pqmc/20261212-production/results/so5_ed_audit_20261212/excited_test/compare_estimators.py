"""One-thread exploratory aggregate comparison on existing N12 archives, with no ED inputs."""
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.linalg import eigh
import json,hashlib

root=Path('/nfs/work/researcher/DQCP_PQMC_20261211_so5_v2/campaigns/stage1_ed_closure_20261211/points/N12_g1.0')
channels=['phi_perp','dJ','tensor_T','dT']
def load(arm):
    path=root/f'N12_g1.0_{arm}.json'
    d=json.loads(path.read_bytes());p=d['plan']
    t=np.array(p['taus'])
    assert p['g']==d['g']==1 and np.allclose(t,np.arange(26)*.04)
    assert np.allclose(np.diff(p['pairs'],axis=1).ravel()*.04,np.repeat(t,4))
    acc=[]; ids=[]
    for rec in d['checkpoint_files']:
        f=Path(rec['path'])
        assert root in f.parents
        with np.load(f,allow_pickle=False) as z:
            assert z['chain_ids'].tolist()==rec['chain_ids']
            ids+=rec['chain_ids']
            for b in (1,2,3):assert (z[f'B{b}_count']==120).all()
            vals=np.stack([sum(z[f'B{b}_channel_{ch}'].real for b in (1,2,3)) for ch in channels],axis=1)
            acc.append(vals.reshape(len(vals),len(channels),len(t),4).mean(axis=-1))
    assert ids==d['planned_chain_ids']==d['completed_chain_ids']==list(range(len(ids)))
    # Common positive weight denominator cancels from all free-amplitude fits and GEVP.
    a=np.concatenate(acc)
    assert np.isfinite(a).all()
    return t,a,hashlib.sha256(path.read_bytes()).hexdigest()

def summaries(x,folds=1):
    x=np.asarray(x)
    if not np.isfinite(x).all():return {'invalid_count':int((~np.isfinite(x)).sum())}
    v=np.concatenate([np.sqrt((len(z)-1)/len(z))*(z-z.mean()) for z in np.split(x[1:],folds)])
    return {'value':float(x[0]),'se':float(np.linalg.norm(v)),'largest_jk_share':float((v*v).max()/(v@v)) if v@v>0 else 0.}
def replicas(x):
    total=x.sum(axis=0)
    return np.vstack([total,total-x])
def ratios(x):return x/x[:,0,None]
def single(t,x,ix):
    u=t[ix];u=u-u.mean()
    if (x[:,ix]<=0).any():raise ValueError('nonpositive')
    return -(np.log(x[:,ix])@u)/(u@u)
def fit_two(t,x,ix):
    t=t[ix];u=t-t.mean()
    z=np.log(x[:,ix])
    # Eliminate slope and intercept analytically at each (log r, log gap).
    P=np.eye(len(t))-1./len(t)-np.outer(u,u)/(u@u)
    def response(q):
        r,d=np.exp(q)
        a=r*np.exp(-t*d)
        v=a/(1+a)
        return np.log1p(a),np.stack([v,-d*t*v],axis=1)
    results=[];singular=0
    for y in z:
        fun=lambda q:P@(response(q)[0]-y)
        jac=lambda q:P@response(q)[1]
        opt=least_squares(fun,np.log([.05,3.]),jac=jac,bounds=([-16.,-7.],[7.,7.]),gtol=1e-13,xtol=1e-11,ftol=1e-11,max_nfev=140)
        form,j=response(opt.x);E=-u@(y-form)/(u@u)
        if (not opt.success or E<=0 or np.any(abs(opt.active_mask)) or np.linalg.cond(P@j)>1e6):
            singular+=1
        results.append([E,*np.exp(opt.x)])
    vals=np.array(results)
    stats={'invalid_or_boundary':singular,'total':len(vals)}
    if not singular:
        stats.update({k:summaries(vals[:,i]) for i,k in enumerate(['E','ratio','gap'])})
    return stats,vals[:,0] if not singular else None

def heldout(t,x,ix):
    h=3;t0=2;td=4
    # Fixed two-fold split, exchange train and test, average slopes. Retrain each deletion.
    A,B=[ratios(replicas(y)) for y in np.split(x,2)]
    n=len(x)//2
    rec={}
    def solve(curves):
        vs=[];info=[];ev=[]
        for y in curves:
            matrix=lambda i:np.array([[y[i],y[i+h]],[y[i+h],y[i+2*h]]])
            a,b=matrix(t0),matrix(td)
            w=np.linalg.eigvalsh(a)
            info.append(w[0]/w[1])
            if w[0]<=1e-8*w[1]:
                vs.append([0.,0.]);ev.append([np.nan,np.nan]);continue
            val,q=eigh(b,a)
            vs.append(q[:,-1]);ev.append(val)
        return np.array(vs),np.array(info),np.array(ev)
    va,ia,ea=solve(A);vb,ib,eb=solve(B)
    for k,g,e in (('A',ia,ea),('B',ib,eb)):
        rec[k]={'central_metric_ratio':float(g[0]),'eigenvalues':e[0].tolist() if np.isfinite(e[0]).all() else None,
                'invalid_metric':int(np.sum(g<=1e-8)),'invalid_spectrum':int(np.sum((e[:,0]<=0)|(e[:,1]>=1)))}
    if any(rec[k]['invalid_metric'] or rec[k]['invalid_spectrum'] for k in ('A','B')):
        rec['status']='unresolved_metric_or_spectrum'
        return rec
    idx1=np.r_[np.arange(n+1),np.zeros(n,int)]
    idx2=np.r_[0,np.zeros(n,int),np.arange(1,n+1)]
    def project(v,C):
        a,b=v[:,0,None],v[:,1,None]
        return a*a*C[:,:-2*h]+2*a*b*C[:,h:-h]+b*b*C[:,2*h:]
    signals=[project(va[idx1],B[idx2]),project(vb[idx2],A[idx1])]
    if any((y[:,ix]<=0).any() for y in signals):
        rec['status']='unresolved_signal'
        return rec
    def f(sub):
        return sum(single(t,y,sub) for y in signals)/2.
    rec['status']='exploratory'
    rec['projected']=summaries(f(ix),2)
    rec['half_shift']=summaries(f(ix[6:])-f(ix[:6]),2)
    rec['matched_center']=summaries((single(t,A[idx1],ix+h)+single(t,B[idx2],ix+h))/2.,2)
    return rec

def inspect(t,x):
    M=ratios(replicas(x))
    ix=np.arange(7,19)
    old=single(t,M,ix)
    out={'old':summaries(old),'half_shift':summaries(single(t,M,ix[6:])-single(t,M,ix[:6])),
         'late':summaries(single(t,M,np.arange(15,26))),'shift_gevp':heldout(t,x,ix)}
    vals=[]
    for key,a,b in [('two',1,18),('two_trim',3,18),('two_extend',1,25)]:
        out[key],v=fit_two(t,M,np.arange(a,b+1))
        vals.append(v)
    if vals[0] is not None:
        out['two_minus_old']=summaries(vals[0]-old)
        for key,x2 in zip(['trim_minus_two','extend_minus_two'],vals[1:]):
            if x2 is not None:out[key]=summaries(x2-vals[0])
    return out
if __name__=='__main__':
    for arm in ['main','init_zeros','theta_deep']:
        t,all_data,sha=load(arm)
        for i,ch in enumerate(channels):
            r=dict(arm=arm,ch=ch,n=len(all_data),manifest_sha256=sha,**inspect(t,all_data[:,i]))
            print(json.dumps(r,allow_nan=False),flush=True)

