"""One error policy for spectra, projected modes and three-point responses.

SE is a deterministic residual diagnostic. It is not a confidence interval.
Main/window, same-window model, and route differences are separate quantities.
"""
from __future__ import annotations
import json, math
import numpy as np

def finite(v):
    try:return math.isfinite(float(v))
    except (TypeError,ValueError):return False

def fit_model(ns,ys,model='linear',min_points=4):
    ns=list(map(int,ns));y=np.asarray(ys,dtype=float)
    if len(set(ns))!=len(ns) or any(n<=0 for n in ns):raise ValueError('Invalid N axis')
    if len(y)!=len(ns) or not np.isfinite(y).all():raise ValueError('Non-finite or unpaired fit input')
    if model not in ('linear','quadratic','sqrt'):raise ValueError('Undefined fit model')
    degree=2 if model=='quadratic' else 1
    base={'status':'insufficient_points','value':np.nan,'se':np.nan,'Ns':ns,'model':model,'residual_rms':np.nan,'dof':len(ns)-degree-1}
    if len(ns)<max(min_points,degree+2):return base
    x=np.asarray(ns,dtype=float)**(-.5 if model=='sqrt' else -1.)
    if degree==1:
        u=x-x.mean();v=y-y.mean();su=float(u@u)
        if su<=0:return {**base,'status':'rank_deficient'}
        slope=float(u@v/su);value=float(y.mean()-slope*x.mean())
        residual=y-value-slope*x;variance=float(residual@residual)/(len(ns)-2)
        se=math.sqrt(max(0,variance*(1/len(ns)+float(x.mean())**2/su)))
    else:
        design=np.column_stack([np.ones(len(ns)),x,x*x]);q,r=np.linalg.qr(design,mode='reduced')
        if np.linalg.matrix_rank(r)<3:return {**base,'status':'rank_deficient'}
        coef=np.linalg.solve(r,q.T@y);residual=y-design@coef
        variance=float(residual@residual)/(len(ns)-3);ri=np.linalg.inv(r)
        se=math.sqrt(max(0,variance*float((ri@ri.T)[0,0])));value=float(coef[0])
    return {**base,'status':'ok','value':value,'se':se,'residual_rms':float(np.sqrt(np.mean(residual**2)))}

def _json(value):
    def clean(x):
        if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
        if isinstance(x,list):return [clean(v) for v in x]
        if isinstance(x,(float,np.floating)) and not finite(x):return None
        if isinstance(x,np.generic):return x.item()
        return x
    return json.dumps(clean(value),ensure_ascii=False,allow_nan=False)

def extrapolate_policy(values,config=None):
    config=config or {};sizes=list(map(int,config.get('sizes',range(5,11))))
    main=list(map(int,config.get('main_sizes',sizes[1:])))
    windows=[list(map(int,w)) for w in config.get('window_sizes',[sizes[:-1],sizes[2:]])]
    if len(set(sizes))!=len(sizes) or len(set(main))!=len(main) or not set(main)<=set(sizes):raise ValueError('Invalid configured fit windows')
    data={int(n):float(y) for n,y in values.items() if finite(y)}
    def fit(window,model='linear'):
        nn=[n for n in window if n in data]
        return fit_model(nn,[data[n] for n in nn],model)
    f=fit(main);actual=f['Ns'];alts=[fit(w) for w in windows]
    shifts=[abs(a['value']-f['value']) for a in alts if a['status']=='ok' and f['status']=='ok']
    sy=max(shifts) if shifts else np.nan
    q=fit(actual,'quadratic');s=fit(actual,'sqrt')
    qs=abs(q['value']-f['value']) if q['status']=='ok' and f['status']=='ok' else np.nan
    ss=abs(s['value']-f['value']) if s['status']=='ok' and f['status']=='ok' else np.nan
    model_shifts=[v for v in (qs,ss) if finite(v)]
    qa=fit(sizes,'quadratic');sa=fit(sizes,'sqrt')
    complete_windows=len(shifts)==len(windows) and all(a['Ns']==w for a,w in zip(alts,windows))
    return dict(lambda_3j_inf=f['value'],SE=f['se'],sys_window=sy,
        err_main=math.hypot(f['se'],sy) if finite(f['se']) and finite(sy) else np.nan,
        fit_status=f['status'],fit_Ns=';'.join(map(str,actual)),main_window_complete=actual==main,
        window_sensitivity_status='complete' if complete_windows else 'partial' if shifts else 'unavailable',window_fits_json=_json(alts),
        quadratic_intercept=q['value'],quadratic_SE=q['se'],quadratic_Ns=';'.join(map(str,q['Ns'])),quadratic_model_shift=qs,
        sqrt_intercept=s['value'],sqrt_SE=s['se'],sqrt_Ns=';'.join(map(str,s['Ns'])),sqrt_model_shift=ss,
        same_main_quadratic_intercept=q['value'],same_main_quadratic_SE=q['se'],same_main_quadratic_status=q['status'],same_main_quadratic_Ns=';'.join(map(str,q['Ns'])),
        same_main_sqrt_intercept=s['value'],same_main_sqrt_SE=s['se'],same_main_sqrt_status=s['status'],same_main_sqrt_Ns=';'.join(map(str,s['Ns'])),
        model_diff=max(model_shifts) if model_shifts else np.nan,model_diff_status='complete' if len(model_shifts)==2 else 'partial' if model_shifts else 'unavailable',
        model_difference_window='same_actual_N_as_main_fit',
        all_sizes_quadratic_intercept=qa['value'],all_sizes_quadratic_Ns=';'.join(map(str,qa['Ns'])),
        all_sizes_sqrt_intercept=sa['value'],all_sizes_sqrt_Ns=';'.join(map(str,sa['Ns'])),
        main_error_definition='hypot(residual_SE,max_reference_linear_window_shift)',
        model_error_definition='max_abs_intercept_shift_quadratic_or_sqrt_on_same_main_sizes',
        error_interpretation='deterministic_sensitivity_not_full_physical_uncertainty_or_statistical_CI')
