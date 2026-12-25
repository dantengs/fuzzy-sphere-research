"""Connected ratios, their full-chain linearizations, and the two-point orbit law."""
import numpy as np

KEYS=("one","late","two","j")


def expand(x,t):
    return x.reshape((len(x),)+(1,)*(t.ndim-1))


def weighted(weights,raw):
    return {k:expand(weights,raw[k])*raw[k] for k in KEYS}


def means(den,num):
    m={k:num[k].sum(axis=0)/den.sum() for k in KEYS}
    # Late already carries the adjoint. Keep the ordered late x early product.
    m["conn"]=m["two"]-m["late"][:,:,None]*m["one"][:,None,:]
    m["den"]=den.mean()
    return m


def influence(den,num,m):
    z={k:(num[k]-expand(den,num[k])*m[k])/m["den"] for k in KEYS}
    dc=(z["two"]-z["late"][:,:,:,None]*m["one"][:,None,:]
        -m["late"][:,:,None]*z["one"][:,:,None,:])
    return np.column_stack((den-m["den"],dc.reshape(len(den),-1),z["j"]))


def pack(m):
    return np.r_[m["den"],m["conn"].ravel(),m["j"]]


def analyze(original,den_old,path,factors,num,p,compare,private):
    # Compare the actual archived estimator with the paired one. Keep the
    # replayed and archived weights distinct even if their QR differs by ulps.
    a0=weighted(den_old,original)
    d=factors[:,2]
    mu=means(den_old,a0)
    nu=means(d,num)
    h0=influence(den_old,a0,mu)
    h1=influence(d,num,nu)
    common=influence(d,num,mu)
    a,b=[influence(v["ratio"],weighted(v["ratio"],v),mu) for v in path]
    p,q=p[:,0,None],p[:,1,None]
    compare("conditional_influence",common,p*a+q*b)
    compare("original_center",h0.mean(0),np.zeros(h0.shape[1]))
    compare("paired_center",h1.mean(0),np.zeros(h1.shape[1]))
    # Population moments across the observed orbits, with the original-chain
    # center held fixed. This decomposition has no lagged covariance terms.
    stats={}
    records=dict(old=h0,paired=h1,common=common,first=a,second=b)
    for key,part in [("real",np.real),("imag",np.imag)]:
        x,y,m=map(part,(a,b,common))
        eliminated=p*q*(x-y)**2
        compare(key+"_conditional_second",m*m+eliminated,p*x*x+q*y*y)
        center=m.mean(0)
        completed=(p*(x-center)**2+q*(y-center)**2).mean(0)
        removed=eliminated.mean(0)
        remaining=m.var(0)
        compare(key+"_total_variance",completed,removed+remaining)
        records["eliminated_"+key]=eliminated
        stats[key]=dict(original=part(pack(mu)),paired=part(pack(nu)),
                        empirical_original=part(h0).var(0),empirical_paired=part(h1).var(0),
                        completed=completed,conditional=removed,remaining=remaining)
    labels=["denominator"]+[f"C{a}{b}_i{i}" for i in range(12)
                           for a in (0,2,4) for b in (0,2,4)]+[f"J_i{i}" for i in range(12)]
    np.savez(private/"influence.npz",labels=np.array(labels),**records)
    result={}
    for i,label in enumerate(labels):
        result[label]={}
        for key in ("real","imag"):
            row={name:float(v[i]) for name,v in stats[key].items()}
            row["conditional_fraction"]=row["conditional"]/row["completed"] if row["completed"] else None
            result[label][key]=row
    return result
