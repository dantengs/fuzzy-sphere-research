"""Declared model/window extrapolation, with deterministic sensitivity envelopes.

Finite-size observations are not treated as independent random samples.
"""
from pathlib import Path
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import json
import math
import hashlib
import numpy as np

ROOT=Path(__file__).resolve().parent
PROTOCOL=json.loads((ROOT/'protocol.json').read_text(encoding='utf-8'))
FIXED={k:tuple(v) for k,v in PROTOCOL['fixed_models'].items()}
ALL_MODELS=tuple(FIXED)+('F3','F4')


def clean(obj):
    if isinstance(obj,dict):return {str(k):clean(v) for k,v in obj.items()}
    if isinstance(obj,(tuple,list)):return [clean(v) for v in obj]
    if isinstance(obj,np.ndarray):return clean(obj.tolist())
    if isinstance(obj,(np.integer,)):return int(obj)
    if isinstance(obj,(np.floating,)):obj=float(obj)
    if isinstance(obj,float) and not math.isfinite(obj):return None
    return obj


def floor_value(y,eps):
    return max(float(np.max(eps,initial=0)),1e-10*max(1.,float(np.max(np.abs(y),initial=0))))


def fit_fixed(ns,y,eps,model,profile=True):
    n=np.asarray(ns,float);y=np.asarray(y,float);eps=np.asarray(eps,float)
    powers=FIXED[model]
    if len(n)<len(powers)+1:raise ValueError('insufficient points')
    ref=float(np.exp(np.log(n).mean()))
    X=np.column_stack([np.ones(len(n))]+[(ref/n)**p for p in powers])
    pinv=np.linalg.pinv(X,rcond=1e-14)
    beta=pinv@y
    pred=X@beta;res=y-pred
    sse=float(res@res);rms=math.sqrt(sse/len(n))
    h=pinv[0]
    floor=floor_value(y,eps)
    rmslim=2*rms+floor
    radius=math.sqrt(max(0.,len(n)*rmslim*rmslim-sse))*float(np.linalg.norm(h))
    copy_radius=float(np.abs(h)@eps)
    effects=[abs(float(b))*float(np.ptp(X[:,j+1])) for j,b in enumerate(beta[1:])]
    effect_floor=max(3*rms,3*float(np.max(eps,initial=0)),floor)
    active=[p for p,e in zip(powers,effects) if e>effect_floor]
    return dict(model=model,ns=list(map(int,n)),n=len(n),df=len(n)-len(beta),a=float(beta[0]),
        Nref=ref,powers=powers,beta=beta.tolist(),predicted=pred.tolist(),residuals=res.tolist(),
        SSE=sse,RMSE=rms,condition=float(np.linalg.cond(X)),
        intercept_weights_at_fixed_p=h.tolist(),copy_radius=copy_radius,
        effective_fixed_basis=active,profile={'RMS_limit':rmslim,'a_envelope':[float(beta[0]-radius),float(beta[0]+radius)]})


def fit_model(ns,y,eps,model,profile=True):
    if model in FIXED:return fit_fixed(ns,y,eps,model,profile)
    from free_power import fit_free
    r=fit_free(ns,y,kind=model,eps=eps,profile=profile)
    r['model']=model
    r['ns']=list(map(int,ns))
    weights=r.get('intercept_weights_at_fixed_p')
    r['copy_radius']=float(np.abs(weights)@np.asarray(eps)) if weights is not None else None
    return r


def predict(fit,ns):
    if fit['model'] in FIXED:
        n=np.asarray(ns,float)
        X=np.column_stack([np.ones(len(n))]+[(fit['Nref']/n)**p for p in fit['powers']])
        return X@np.array(fit['beta'])
    from free_power import predict as free_predict
    return np.asarray(free_predict(fit,ns),float)


def finite_number(a):
    return a is not None and np.isfinite(float(a))


def best_convergent(fit):
    if not finite_number(fit.get('a')):return False
    if fit['model'] in FIXED:return True
    return bool(fit.get('finite_limit',float(fit['p'])>0)) and float(fit['p'])>0 and not fit.get('search',{}).get('boundary_best',False)


def envelope(fit):
    env=fit.get('profile',{}).get('a_envelope')
    if isinstance(env,dict):env=[env.get('low',env.get('min')),env.get('high',env.get('max'))]
    if not env or not all(finite_number(x) for x in env):return None
    radius=fit.get('copy_radius') or 0.
    return [float(env[0])-radius,float(env[1])+radius]


def profile_bad(fit):
    p=fit.get('profile') or {}
    flags=[]
    if not best_convergent(fit):flags.append('free_p_best_nonconvergent')
    if p.get('accepts_negative'):flags.append('free_p_profile_accepts_negative')
    if p.get('accepts_zero'):flags.append('free_p_profile_accepts_zero')
    if p.get('reaches_boundary'):flags.append('free_p_profile_hits_search_boundary')
    if envelope(fit) is None:flags.append('free_p_intercept_not_bounded')
    return flags


def cross_validate(ns,y,eps,model):
    ns=np.array(ns,int);y=np.array(y,float);eps=np.array(eps,float)
    predicted=[];folds=[]
    for j in range(len(ns)):
        keep=np.arange(len(ns))!=j
        try:
            r=fit_model(ns[keep],y[keep],eps[keep],model,profile=False)
            val=float(predict(r,[ns[j]])[0])
            predicted.append(val)
            folds.append(dict(held_out_N=int(ns[j]),prediction=val,
                intercept=r.get('a'),p=r.get('p'),best_convergent=best_convergent(r),
                train_ns=ns[keep].tolist()))
        except Exception as err:
            return dict(success=False,error=type(err).__name__+': '+str(err),folds=folds)
    errors=np.array(predicted)-y
    return dict(success=True,RMS=float(np.sqrt(np.mean(errors**2))),
        largest_N_error=float(abs(errors[-1])),folds=folds)


def one_series(series):
    ns=np.array(series['ns'],int);y=np.array(series['y'],float);eps=np.array(series['eps'],float)
    v=dict(zip(ns,y))
    tail=float(np.median([abs(v[n]-v[n-1]) for n in (9,10,11)]))
    cv_limit=.25*tail+2*float(np.max(eps,initial=0))+1e-10*max(1.,float(np.max(abs(y))))
    fits=[]
    errors=[]
    for start in (5,6,7,8):
        if start<ns[0]:continue
        mask=ns>=start;n=ns[mask];vals=y[mask];e=eps[mask]
        for model in ALL_MODELS:
            k=len(FIXED[model])+1 if model in FIXED else 3 if model=='F3' else 4
            if len(n)<k:continue
            df=len(n)-k
            try:
                r=fit_model(n,vals,e,model,profile=df>=2)
                r.update(window_start=start,df=df,role='main' if df>=2 else 'diagnostic_df1' if df==1 else 'interpolation_df0')
                if df>=2:
                    cv=cross_validate(n,vals,e,model)
                    r['CV']=cv
                    r['adequate_predictive']=bool(cv['success'] and cv['RMS']<=cv_limit and cv['largest_N_error']<=cv_limit)
                    r['finite_profile']=not profile_bad(r) if model not in FIXED else True
                else:
                    r['adequate_predictive']=False
                fits.append(r)
            except Exception as err:
                errors.append(dict(model=model,window_start=start,error=type(err).__name__+': '+str(err)))
    main=[r for r in fits if r['df']>=2]
    adequate=[r for r in main if r['adequate_predictive']]
    reasons=[]
    if len(ns)<7:reasons.append('insufficient_sizes_for_two_F4_main_windows')
    f4main=[r for r in main if r['model']=='F4']
    f4valid=[r for r in f4main if r['adequate_predictive'] and r.get('finite_profile')]
    if len(f4main)<2 and len(ns)>=7:reasons.append('F4_main_fit_missing_or_failed')
    for r in f4main:
        if not r['adequate_predictive']:reasons.append('F4_predictive_validation_failed')
        reasons.extend(profile_bad(r))
    if len(f4valid)<2:reasons.append('F4_window_stability_not_established')

    fixed_counts=Counter(r['model'] for r in adequate if r['model'] in FIXED)
    verified_fixed=[m for m,c in fixed_counts.items() if c>=2]
    basis_windows=defaultdict(set)
    for r in adequate:
        if r['model'] in FIXED:
            basis_windows[tuple(r['effective_fixed_basis'])].add(r['window_start'])
    bases={b for b,windows in basis_windows.items() if b and len(windows)>=2}
    if len(bases)<2:reasons.append('fewer_than_two_distinct_fixed_correction_bases')

    pool=[]
    valid=[]
    for r in adequate:
        if r['model'] not in FIXED and profile_bad(r):continue
        bounds=envelope(r)
        if bounds:
            pool.extend(bounds);valid.append(r)
        # Refitted leave-one-out a values are diagnostics, not df>=2 fits.
        for fold in r.get('CV',{}).get('folds',[]):
            if fold['best_convergent'] and finite_number(fold['intercept']):
                pool.append(float(fold['intercept']))
            elif r['model']=='F4':
                reasons.append('F4_leave_one_out_nonconvergent')
    diag=[r for r in fits if r['model']=='F4' and r['df']==1]
    for r in diag:
        if best_convergent(r):pool.append(float(r['a']))
        else:reasons.append('F4_shorter_window_nonconvergent')
    low=min(pool) if pool else None
    high=max(pool) if pool else None
    center=(low+high)/2 if low is not None else None
    systematic=(high-low)/2 if low is not None else None
    scale=max(abs(center or 0),abs(float(y[-1])),float(np.ptp(y)),1e-12)
    ratio=systematic/scale if systematic is not None else None
    if ratio is None:reasons.append('no_finite_validated_envelope')
    elif ratio>.05:reasons.append('model_window_profile_spread_exceeds_5percent')
    if series['kind']=='OPE' and not series['metadata']['phase_convention'].startswith('signed'):
        if low is not None and low<0:reasons.append('magnitude_limit_includes_negative_values')
    if series['kind']=='spectrum' and series['metadata']['category']=='P':
        bound=.5 if int(series['metadata']['L'])==0 else int(series['metadata']['L'])+1
        if center is not None and center<bound:reasons.append('primary_limit_below_unitarity_bound')
    nonprecision=sorted(set(r for r in reasons if r!='model_window_profile_spread_exceeds_5percent'))
    stable=not reasons
    status='stable' if stable else 'insufficient_information' if len(ns)<7 else 'unreliable'
    p_best={str(r['window_start']):r.get('p') for r in f4main}
    def spread(items):
        a=[float(r['a']) for r in items if finite_number(r.get('a'))]
        return (max(a)-min(a))/2 if a else None
    model_centers=defaultdict(list)
    for r in valid:model_centers[r['model']].append(r['a'])
    model_values=[float(np.median(v)) for v in model_centers.values()]
    components=dict(model_half_range=(max(model_values)-min(model_values))/2 if model_values else None,
        maximum_within_model_window_half_range=max((spread([r for r in valid if r['model']==m]) or 0. for m in model_centers),default=None),
        maximum_observed_copy_intercept_radius=max((r.get('copy_radius') or 0. for r in valid),default=None))
    return dict(id=series['id'],kind=series['kind'],metadata=series['metadata'],ns=series['ns'],y_N11=float(y[-1]),
        eps_max=float(np.max(eps,initial=0)),cv_limit=cv_limit,tail_step_scale=tail,
        status=status,stable=stable,reasons=sorted(set(reasons)),
        central=center if stable else None,systematic=systematic if stable else None,
        diagnostic_envelope=[low,high],diagnostic_midpoint=center,diagnostic_radius=systematic,
        precision_ratio=ratio,other_stability_gates_passed=not nonprecision,
        p_F4_by_main_window=p_best,verified_fixed_models=verified_fixed,effective_fixed_bases=[list(b) for b in bases],
        effective_fixed_basis_window_counts={','.join(map(str,b)):len(windows) for b,windows in basis_windows.items() if b},
        components=components,fits=fits,fit_errors=errors,
        method_caveat='finite-N conditional sensitivity envelope; not Gaussian sigma or guaranteed error of the true continuum limit')


def run(workers=4):
    inputs=json.loads((ROOT/'inputs.json').read_text(encoding='utf-8'))
    rows=inputs['series']
    results=[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(one_series,s):s['id'] for s in rows}
        for f in as_completed(futures):
            r=f.result();results.append(r)
            if len(results)%10==0 or len(results)==len(rows):
                print('completed',len(results),'/',len(rows),dict(Counter(x['status'] for x in results)),flush=True)
                (ROOT/'results_partial.json').write_text(json.dumps(clean(results),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    byid={r['id']:r for r in results};results=[byid[s['id']] for s in rows]
    summary={k:dict(Counter(r['status'] for r in results if r['kind']==k)) for k in ('spectrum','OPE')}
    summary['precision_sensitivity']={str(t):sum(r['other_stability_gates_passed'] and r['precision_ratio'] is not None and r['precision_ratio']<=t for r in results) for t in (.01,.05,.10)}
    out=dict(code_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ('systematic_analysis.py','free_power.py','prepare_inputs.py')},
             protocol_sha256=hashlib.sha256((ROOT/'protocol.json').read_bytes()).hexdigest(),
             inputs_sha256=hashlib.sha256((ROOT/'inputs.json').read_bytes()).hexdigest(),summary=summary,results=results)
    (ROOT/'analysis.json').write_text(json.dumps(clean(out),ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=True))


if __name__=='__main__':
    run()
