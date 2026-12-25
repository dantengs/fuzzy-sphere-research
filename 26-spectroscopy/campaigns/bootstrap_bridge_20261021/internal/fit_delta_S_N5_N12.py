"""Fit only the eight rounded Delta_S values supplied by the user on 2026-10-22.

These are not substituted for the frozen full-precision N5--10 spectrum.
No bootstrap target or presumed limiting Delta_S is used for model selection.
"""
from pathlib import Path
import json
import numpy as np

OUT=Path(__file__).resolve().parent
n=np.arange(5.,13.)
y=np.array([2.9977,2.9365,2.8945,2.8654,2.8452,2.8313,2.8219,2.8158])
p=1.452098527765692
models={'linear_1N':[1.], 'quadratic_1N':[1.,2.],
        'CPT_three_parameters':[1.,p], 'CPT_four_parameters':[1.,p,2.]}

def matrix(x,powers):
    return np.column_stack([np.ones(len(x))]+[(8/x)**q for q in powers])

fits=[]
for name,powers in models.items():
    for start in [5,6,7,8]:
        mask=n>=start;X=matrix(n[mask],powers)
        b=np.linalg.lstsq(X,y[mask],rcond=None)[0]
        fitted=X@b;res=y[mask]-fitted
        # Deterministic bound if each displayed datum was independently rounded
        # to four decimal places; this is not a truncation or physics error bar.
        weights=np.linalg.pinv(X)[0]
        rounding_bound=float(5e-5*np.sum(np.abs(weights)))
        fits.append(dict(model=name,start_N=start,last_N=12,n_data=int(mask.sum()),
                         parameter_count=len(b),residual_dof=int(mask.sum())-len(b),
                         powers=powers,coefficients_scaled_8_over_N=b.tolist(),
                         coefficients_in_N=[float(b[0])]+[float(b[j+1]*8**q) for j,q in enumerate(powers)],
                         intercept=float(b[0]),rmse=float(np.sqrt(np.mean(res**2))),
                         max_residual=float(np.max(np.abs(res))),rounding_only_intercept_bound=rounding_bound,
                         condition_scaled=float(np.linalg.cond(X)),
                         fitted_values=fitted.tolist(),residuals=res.tolist(),
                         prediction_N13=float((matrix(np.array([13.]),powers)@b)[0]),
                         interpretation='conditional_intercept_not_certified_continuum'))

holdouts=[]
for name,powers in models.items():
    mask=n<=10;X=matrix(n[mask],powers)
    b=np.linalg.lstsq(X,y[mask],rcond=None)[0]
    predictions=matrix(n[~mask],powers)@b
    holdouts.append(dict(model=name,train_N=[5,6,7,8,9,10],test_N=[11,12],
                         predictions=predictions.tolist(),actual=y[~mask].tolist(),
                         residual_dof_training=int(mask.sum())-len(b),
                         rmse=float(np.sqrt(np.mean((predictions-y[~mask])**2)))))

report=dict(input_N=n.astype(int).tolist(),input_Delta_S=y.tolist(),
            data_precision='four decimal places exactly as supplied; no statistical errors supplied',
            cpt_exponent=p,cpt_exponent_status='fixed proxy from earlier independent N10 S-prime dimension, not exact CFT exponent',
            fits=fits,forward_holdouts=holdouts,
            conclusion='Finite-window curves can be fitted, but a unique infinite-N intercept is not stable across truncations or windows. Four-parameter small residual is not asymptotic evidence.')
(OUT/'fit_delta_S_N5_N12.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'all_eight_point_fits':[r for r in fits if r['start_N']==5],
                  'three_parameter_CPT_windows':[dict(start_N=r['start_N'],intercept=r['intercept'],rmse=r['rmse'],rounding_bound=r['rounding_only_intercept_bound']) for r in fits if r['model']=='CPT_three_parameters'],
                  'holdouts':holdouts},ensure_ascii=False,indent=2))
