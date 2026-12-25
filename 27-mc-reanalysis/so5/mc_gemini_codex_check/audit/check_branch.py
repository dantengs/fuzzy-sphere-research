"""Verify the exceptional protected solution with its original rule, and locate poles."""
from rescore import prior,score,data,correlation,TIME,THETA,save,HERE
import numpy as np,json
from scipy.linalg import solve_triangular

def branch(v,arr,R):
    # This test is only for A, Joint_CFP_noFS, N>=25.
    p0,p1,p2,k=v
    x=THETA[-9:]-THETA[-1]
    t=TIME[2:,None]
    u=p0+p1*x+p2*x*x
    a=np.sqrt(k)
    tpole=(np.arctan(u*a)-np.pi/2)/a
    points=[dict(j=i+8,initial=val,t_pole=tp,N_pole=193*np.exp(2*tp),crosses_interval=int(tp>=t.min())) for i,(val,tp) in enumerate(zip(u,tpole))]
    # Legacy protection before evaluating the trigonometric solution.
    tau=np.tan(np.clip(a*t,-1.48,1.48))/a
    den=1+k*u*tau
    z=(u-tau)/np.maximum(.05,den)
    Q,sigma=arr[:,1:,2:,-9:].transpose(0,2,3,1)
    whiten=lambda f:solve_triangular(np.linalg.cholesky(R),(f/sigma).reshape(-1,4).T,lower=True).T.ravel()
    M=np.stack([whiten(term[...,None]*unit) for term in [np.ones_like(z),-z,z**2] for unit in np.eye(4)],axis=1)
    b=whiten(Q)
    e=b-M@np.linalg.lstsq(M,b,rcond=None)[0]
    penalty=50*np.maximum(.05-den,0.)
    adjusted=e+np.linalg.norm(penalty)/np.sqrt(e.size)
    return points,dict(guarded_chi2=adjusted@adjusted,guarded_without_penalty=e@e,
        protected_inputs=int((np.abs(a*t)>1.48).sum()),floor_count=int((den<.05).sum()),
        n_poles=int(sum(d['crosses_interval'] for d in points)),n_angles=len(points))

if __name__=='__main__':
    key=('A','joint9','all_S1',25,'Joint_CFP_noFS')
    record,v,old=prior()[key]
    arr=data('A')
    R,_=correlation('A',arr)
    pts,diag=branch(v,arr,R)
    diag.update(archived_chi2=old,unrestricted_endpoint_chi2=score(key,v,arr,R,16)['chi2'])
    assert abs(old-diag['guarded_chi2'])<1.e-7
    save('branch_crossings.csv',pts)
    (HERE/'branch_check.json').write_text(json.dumps(diag,indent=2)+'\n',encoding='utf8')
    print(diag)

