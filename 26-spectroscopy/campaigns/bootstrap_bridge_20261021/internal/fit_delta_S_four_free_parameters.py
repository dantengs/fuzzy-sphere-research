"""Equal-weight four-free-parameter fit: a+b/N+c/N**p.

Stable divided-difference basis avoids spurious degeneracy at p=0 and p=1.
Both unrestricted finite-window fits and p>0 continuum-compatible profiles are
reported. Input values are exactly the eight rounded numbers supplied by user.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import minimize_scalar

OUT=Path(__file__).resolve().parent
N=np.arange(5.,13.)
Y=np.array([2.9977,2.9365,2.8945,2.8654,2.8452,2.8313,2.8219,2.8158])

def design(n,p):
    x=8/n;l=np.log(x)
    if abs(p)<1e-7:
        h=x-1-l
    elif abs(p-1)<1e-7:
        h=x*l-x+1
    else:
        h=(np.expm1(p*l)-p*(x-1))/(p*(p-1))
    return np.column_stack([np.ones(len(n)),x,h])

def profile(n,y,p):
    X=design(n,p)
    scales=np.linalg.norm(X,axis=0)
    d=np.linalg.lstsq(X/scales,y,rcond=None)[0]/scales
    r=X@d-y
    return float(r@r),d

fits=[]
for start in [5,6,7,8]:
    mask=N>=start;n=N[mask];y=Y[mask]
    grid=np.linspace(-20,20,8001)
    scores=np.array([profile(n,y,p)[0] for p in grid])
    j=int(np.argmin(scores))
    opt=minimize_scalar(lambda p:profile(n,y,p)[0],bounds=(grid[j-2],grid[j+2]),method='bounded',options={'xatol':1e-12})
    p=float(opt.x);ss,d=profile(n,y,p)
    a=float(d[0]+d[2]/p)
    b=float(8*(d[1]-d[2]/(p-1)))
    c=float(8**p*d[2]/(p*(p-1)))
    pred=a+b/n+c/n**p
    assert np.max(np.abs(pred-design(n,p)@d))<1e-12
    positive_profile=[dict(p=q,RMSE=float(np.sqrt(profile(n,y,q)[0]/len(n)))) for q in [0.,1e-4,.001,.01,.1,.5,1.,1.5,2.,5.,10.,20.,50.]]
    fits.append(dict(start_N=start,end_N=12,n_data=len(n),parameter_count=4,
                     a=a,b=b,c=c,p=p,RMSE=float(np.sqrt(ss/len(n))),
                     max_residual=float(np.max(np.abs(y-pred))),fitted_values=pred.tolist(),residuals=(y-pred).tolist(),
                     search_domain=[-20,20],far_domain_RMSE={str(q):float(np.sqrt(profile(n,y,q)[0]/len(n))) for q in [-50,-30,30,50]},
                     positive_p_profile=positive_profile,
                     interpretation='finite_window_fit; p_negative means a is not an infinite_N limit'))

# Explicit logarithmic boundary: p -> 0 with a and c diverging oppositely.
X=np.column_stack([np.ones(len(N)),1/N,np.log(N)])
co=np.linalg.lstsq(X,Y,rcond=None)[0]
boundary=dict(model='A+B/N+C*log(N)',A=float(co[0]),B=float(co[1]),C=float(co[2]),
              RMSE=float(np.sqrt(np.mean((X@co-Y)**2))),
              relation='p_positive_profile_infimum_at_p_to_zero; not a finite four_parameter_optimum')
report=dict(model='Delta_S(N)=a+b/N+c/N^p',all_four_parameters_free=True,
            input_N=N.astype(int).tolist(),input_Delta_S=Y.tolist(),
            weights='equal; no statistical errors supplied',fits=fits,
            positive_p_boundary=boundary,
            conclusion='Unrestricted fit prefers negative p. Requiring p>0 drives the profile to p->0 with divergent compensating coefficients; no stable finite continuum intercept.')
(OUT/'fit_delta_S_four_free_parameters.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'fits':[{k:r[k] for k in ['start_N','a','b','c','p','RMSE','max_residual']} for r in fits],
                  'positive_p_boundary':boundary},ensure_ascii=False,indent=2))
