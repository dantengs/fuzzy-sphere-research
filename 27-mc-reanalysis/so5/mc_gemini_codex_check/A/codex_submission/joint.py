"""Variable projection in the four-correlator models."""
from models import *
def make_joint(task,names):
    _,_,p,idx,m=task
    opt=tc(task)
    mc,dq,fs,cfp=opt['mc'],opt['dq'],opt['fs'],opt['cfp']
    k=len(names)
    der=dict(zip(names,np.eye(k)))
    tx,x=map(np.ravel,np.meshgrid(t[idx:],theta[7:]-theta[-1],indexing='ij'))
    C,S=[v[1:,idx:,7:].reshape((4,-1)).T for v in (Q,sigma)]
    W=np.linalg.inv(np.linalg.cholesky(R))[None,:,:]/S[:,None,:]
    target=C.copy()
    base=[]
    if cfp:base.extend([('q',i) for i in range(4)])
    else:target-=1-(rd[1:] if dq else r[1:])
    base.extend([('a',i) for i in range(4 if cfp else 3)])
    base.extend([('d',i) for i in range(4)])
    if fs:base.extend([(s,i) for s in ('C','D') for i in range(4)])
    labels=[s+str(i) for s,i in base]
    indices=[i for _,i in base]
    L=len(base)
    colors=W[:,:,indices]
    rhs=(-W@target[:,:,None]).reshape(-1)
    def fun(a):
        v=dict(zip(names,a))
        z,dz,margin,dmargin=analytic_flow(v,der,tx,x,mc,dq)
        b=rhs.copy()
        db=np.zeros((len(rhs),k))
        if not cfp:
            b-=(W[:,:,3]*z[:,None]).ravel()
            db-= (W[:,:,3,None]*dz[:,None,:]).reshape(-1,k)
        terms=dict(q=np.ones_like(z),a=-z,d=z*z)
        dterms=dict(q=np.zeros_like(dz),a=-dz,d=(2*z)[:,None]*dz)
        if fs:
            F=np.exp(-tx*v['omega'])
            terms.update(C=F,D=F*x)
            dterms.update(C=(-tx*F)[:,None]*der['omega'],D=(-tx*F*x)[:,None]*der['omega'])
        T=np.stack([terms[key] for key,_ in base],axis=1)
        dT=np.stack([dterms[key] for key,_ in base],axis=1)
        A=(colors*T[:,None,:]).reshape(-1,L)
        dA=(colors[:,:,:,None]*dT[:,None,:,:]).reshape(-1,L,k)
        U,s,Vt=np.linalg.svd(A,full_matrices=False)
        keep=s>np.finfo(float).eps*max(A.shape)*s[0]
        pinv=(Vt[keep].T/s[keep])@U[:,keep].T
        co=-pinv@b
        residual=A@co+b
        h=np.einsum('nlk,l->nk',dA,co)+db
        J=h-A@(pinv@h)-pinv.T@np.einsum('nlk,n->lk',dA,residual)
        pen,Jpen=protect(margin,dmargin)
        return residual,J,pen,Jpen,dict(pole_margin=margin.min(),linear_cond=s[0]/s[-1],
             linear_rank=keep.sum(),linear_k=L,co=dict(zip(labels,co)))
    return fun

