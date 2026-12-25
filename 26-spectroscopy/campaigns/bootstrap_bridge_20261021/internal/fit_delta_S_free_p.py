"""Free-exponent fits of the eight user-supplied rounded Delta_S values."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import least_squares, minimize_scalar

ROOT=Path(__file__).resolve().parent
N=np.arange(5.,13.)
Y=np.array([2.9977,2.9365,2.8945,2.8654,2.8452,2.8313,2.8219,2.8158])

def profile(n,y,p):
    X=np.column_stack([np.ones(len(n)),(8/n)**p])
    co=np.linalg.lstsq(X,y,rcond=None)[0]
    r=X@co-y
    return float(r@r),co

fits=[]
for start in [5,6,7,8]:
    mask=N>=start;n=N[mask];y=Y[mask]
    # Variable projection: for each free p solve the two linear coefficients.
    grid=np.linspace(.02,20,4000)
    scores=np.array([profile(n,y,p)[0] for p in grid])
    j=int(np.argmin(scores));lo=grid[max(0,j-2)];hi=grid[min(len(grid)-1,j+2)]
    opt=minimize_scalar(lambda p:profile(n,y,p)[0],bounds=(lo,hi),method='bounded',options={'xatol':1e-13})
    p=float(opt.x);ss,co=profile(n,y,p)
    # Independent simultaneous nonlinear fit; no fixed p or bootstrap target.
    solutions=[]
    for initp in [.3,1,2,4,8]:
        ls=least_squares(lambda t:t[0]+t[1]*(8/n)**t[2]-y,[2.7,.1,initp],
                         bounds=([-np.inf,-np.inf,.00001],[np.inf,np.inf,np.inf]),
                         xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=20000)
        solutions.append(ls)
    best=min(solutions,key=lambda x:float(x.fun@x.fun))
    assert abs(float(best.fun@best.fun)-ss)<1e-12
    fitted=co[0]+co[1]*(8/n)**p
    fits.append(dict(start_N=start,end_N=12,n_points=len(n),parameter_count=3,
                     model='Delta_S(N)=Delta_star+a*N^(-p)',
                     Delta_star=float(co[0]),a=float(co[1]*8**p),amplitude_at_N8=float(co[1]),p=p,
                     SSE=ss,RMSE=float(np.sqrt(ss/len(n))),max_residual=float(np.max(np.abs(fitted-y))),
                     fitted_values=fitted.tolist(),residuals=(y-fitted).tolist(),
                     multistart_checks=[dict(p=float(s.x[2]),Delta_star=float(s.x[0]),SSE=float(s.fun@s.fun)) for s in solutions],
                     prediction_N13=float(co[0]+co[1]*(8/13)**p)))

# Predict the newly supplied N11 and N12 without using them in the fit.
mask=N<=10
opt=minimize_scalar(lambda p:profile(N[mask],Y[mask],p)[0],bounds=(.05,10),method='bounded',options={'xatol':1e-12})
ss,co=profile(N[mask],Y[mask],opt.x)
pred=co[0]+co[1]*(8/N[~mask])**opt.x
report=dict(input_N=N.astype(int).tolist(),input_Delta_S=Y.tolist(),
            method='equal-weight least squares; variable-projection free exponent, independently checked by multistart simultaneous nonlinear least squares',
            p_is_fitted_not_fixed=True,fits=fits,
            forward_prediction=dict(train_N=[5,6,7,8,9,10],test_N=[11,12],p=float(opt.x),
                                    Delta_star=float(co[0]),predicted=pred.tolist(),actual=Y[~mask].tolist(),
                                    RMSE=float(np.sqrt(np.mean((pred-Y[~mask])**2)))),
            uncertainty='No pointwise statistical errors were supplied; window variation is a deterministic sensitivity, not a confidence interval.',
            exponent_interpretation='fitted effective finite-window correction exponent; identification with (Delta_irr-3)/2 requires one dominant irrelevant perturbation and the asymptotic regime')
(ROOT/'fit_delta_S_free_p.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'fits':[{k:r[k] for k in ['start_N','Delta_star','a','p','RMSE','max_residual','prediction_N13']} for r in fits],
                  'forward_prediction':report['forward_prediction']},ensure_ascii=False,indent=2))
