"""Post-reveal check of the current fit, paired ratio, error budget and metric."""
import sys,csv
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from paths import read,save,require,archive
from frontend.operators import widths
out=Path(sys.argv[1])
report=read('screen1/details.json')
locked=read('lock1/predictions.json')['methods']
table={r['method']:r for r in csv.DictReader(open('screen1/screen.csv'))}
def close(a,b,tol=5.e-12):
    np.testing.assert_allclose(a,b,rtol=tol,atol=tol)
def jack(x):
    return np.std(x,ddof=1)*(len(x)-1)/np.sqrt(len(x))
def concentration(x):
    z=(x-x.mean())**2
    return dict(min=float(x.min()),max=float(x.max()),max_share=float(max(z)/sum(z)),pair=int(np.argmax(z)))
require(widths(5)[3]==('current_J',3),'wrong column')
def raw(i):
    d=archive.read('sample1/chains/%d/checkpoints/2/state.bin'%i)
    return np.r_[np.sum(d['weight']),sum(d['B%d_spin'%b][:,3].real for b in [1,2,3])]
streams=np.array([raw(i) for i in range(64)])
# Profile out the amplitude analytically, minimize the scalar cost on 0 <= q <= 1.
def independent_fit(y,loo):
    window=slice(3,12)
    x=loo[:,window]
    cov=np.cov(x.T,ddof=1)
    g=np.linalg.inv(cov+np.diag(np.diag(cov)))
    def prof(q):
        v=q**np.arange(x.shape[1])
        residual=y[window]-v*(v@g@y[window])/(v@g@v)
        return residual@g@residual
    fit=minimize_scalar(prof,method='bounded',bounds=(0.,1.),options=dict(xatol=2e-14))
    require(fit.success and 0<fit.x<1,'profile fit')
    return -np.log(fit.x)/.08
def channel(arr):
    a=arr.sum(0)
    y=a[1:]/a[0]
    z=(a-arr)[:,1:]/(a-arr)[:,:1]
    full=independent_fit(y,z)
    gaps=np.array([independent_fit(u,np.delete(z,i,axis=0)) for i,u in enumerate(z)])
    return full,gaps,y,z
J,Jloo,y,z=channel(streams[:32]+streams[32:])
J64,g64,_,_=channel(streams)
e=np.array(report['J_loo'])
close(J,report['J']['candidate_gap'],3.e-7)
close(Jloo,e,3.e-7)
close(jack(Jloo),report['J']['mc']['gap_se'],3.e-7)
J=report['J']['candidate_gap']
jdet=report['J_step_and_continuum']['discrete200']
j0=independent_fit(np.array(jdet['raw']),z)
close(j0,jdet['using_MC_covariance'],3.e-7)
bench=report['benchmark']
values={}
for name,v in locked.items():
    S=v['candidate_gap']
    s=np.array(v['deletion_gap'])
    a=(s-S)*(1/e+1/J)
    b=(s+S)*(1/e-1/J)
    r=2*S/J
    q=2*s/e
    close(a+b,q-r)
    close(r,float(table[name]['Delta_s']))
    close(q,report['data'][name]['delta'])
    close(jack(q),float(table[name]['Delta_se']))
    var=jack(q)**2
    cross=2*np.cov(a,b,ddof=1)[0,1]*(len(a)-1)**2/len(a)
    parts=np.array([jack(a)**2,jack(b)**2,cross])
    close(parts.sum(),var)
    values[name]=dict(gap_loo=concentration(s),ratio_loo=concentration(q),
                      ratio=r,ratio_se=float(jack(q)),var_fraction_S_J_cross=(parts/var).tolist(),
                      unit_SE_from_S_J=[float(jack(a)),float(jack(b))],
                      vs_ED_z=float((r-bench['Delta'])/jack(q)),
                      jack_bias=float(31*(q.mean()-r)),approx95=(r+np.array([-1,1])*1.96*jack(q)).tolist())
d=values['BR']
d['training_SE']=2*read('vacuum/background.json')['BR_training_se']/J
d['with_training_SE']=float(np.hypot(d['training_SE'],d['ratio_se']))
step=float(table['BR']['exact_step_fixed'])
d['matched_ratio']=2*step/jdet['using_MC_covariance']
d['drift_if_exact']=d['matched_ratio']-bench['Delta']
d['J_MC_minus_matched_in_SE']=(J-jdet['using_MC_covariance'])/jack(e)
d['S_MC_minus_matched_in_SE']=(locked['BR']['candidate_gap']-step)/jack(np.array(locked['BR']['deletion_gap']))
# Independent static Gram matrix from the saved single-chain reduction.
with np.load('lock1/vectors.npz') as f:
    fixed=f['F'][0]
    mc=f['C'][0]
x=np.array([4.,0.,-3.,-5.,-6.])
q=np.stack([np.ones(5),x/6,(x*x+x/2-12)/21])
Q=np.column_stack([8*q[:,::2],q*np.array([-3.,1.,-3.,1.,-3.])])
b2=np.r_[np.zeros(3),q[2]]
forms={'multipole4':np.vstack([Q,b2]),'compact4':np.stack([Q[0],fixed,b2,np.eye(8)[0]]),'A':np.eye(8)[1:3]}
gram={}
for k,U in forms.items():
    def metric(C):
        m=U@C@U.T
        scale=1./np.sqrt(np.diag(m))
        return .5*(m+m.T)*np.outer(scale,scale)
    with np.load('reference/job-43354/sealed/discrete200.npz') as sel:
        exact=metric(sel['conn'][0].real)
    measured=metric(mc)
    a=np.linalg.eigvalsh(exact)
    b=np.linalg.eigvalsh(measured)
    close(a[-1]/a[0],report['exact'][k]['discrete200']['condition'],1.e-7)
    require((b[0]<0)==(k!='A'),'metric mismatch')
    gram[k]=dict(exact_spectrum=a.tolist(),MC_spectrum=b.tolist(),delta_norm=float(np.linalg.norm(measured-exact,2)))
save(out/'audit.json',dict(units=32,pairing='i and i+32',methods=values,
     J=dict(full=J,se=float(jack(e)),influence=concentration(e),
            fit_disagreement_max=float(np.max(abs(e-Jloo))),J_chain64=float(J64),se_chain64=float(jack(g64))),
     matrix=gram,description='Post-reveal only. No sample removed. Symmetric decomposition Delta_i-Delta = (s_i-S)(1/j_i+1/J)+(s_i+S)(1/j_i-1/J).'))
