"""Deterministic finite-size extrapolation with declared model/window sensitivity.

No resampling is performed: finite-size values are not independent random data.
"""
import itertools
import numpy as np

MODELS = {
    'M1': (1.0,),
    'M2': (1.0, 2.0),
    'M3': (0.5,),
    'M4': (0.5, 1.0),
}
WINDOWS = [(5,6,7,8,9,10), (6,7,8,9,10), (7,8,9,10)]

def design(ns, model):
    n = np.asarray(ns, dtype=float)
    # Dimensionless rescaling preserves the intercept and improves conditioning.
    return np.column_stack([np.ones(len(n))]+[(8/n)**p for p in MODELS[model]])

def one_fit(values, eps, ns, model):
    ns = tuple(sorted(ns))
    X = design(ns, model)
    if len(ns)-X.shape[1] < 2:
        return None
    if np.linalg.matrix_rank(X) != X.shape[1]:
        return None
    y = np.array([values[n] for n in ns], float)
    pinv = np.linalg.pinv(X)
    beta = pinv@y
    residual = y-X@beta
    s2 = residual@residual/(len(y)-X.shape[1])
    h = pinv[0]
    return dict(model=model, Ns=list(ns), intercept=float(beta[0]),
                se_residual=float(np.sqrt(s2*(h@h))),
                rmse=float(np.sqrt(np.mean(residual**2))),
                observed_copy_radius=float(sum(abs(a)*eps.get(n,0.0) for a,n in zip(h,ns))),
                intercept_weights=h.tolist(), condition=float(np.linalg.cond(X)))

def extrapolate(values, eps, fit_ns, fixed=None):
    values = {int(n):float(v) for n,v in values.items() if np.isfinite(v)}
    fit_ns = sorted(set(fit_ns)&set(values))
    assert len(fit_ns)>=4 and fit_ns[-1]==10
    if fixed is not None:
        return dict(central=float(fixed), se_residual=0., systematic=0., systematic_1N=0., models={},
                    Ns_ref=fit_ns, fit_ns=fit_ns, limited=False, fixed=True, fits=[],
                    window_shift=0.,model_shift=0.,loo_shift=0.,max_copy_radius=0.)
    reference_ns=[n for n in fit_ns if n>=6]
    ref=one_fit(values,eps,reference_ns,'M1')
    assert ref is not None
    fits={}
    for w in WINDOWS:
        ns=tuple(n for n in w if n in fit_ns)
        for model in MODELS:
            for subset in [ns]+[tuple(x for x in ns if x!=n) for n in ns]:
                key=(model,subset)
                if key not in fits:
                    q=one_fit(values,eps,subset,model)
                    if q:
                        q['leave_one_out'] = subset!=ns
                        q['baseline_window'] = subset==ns
                        q['has_leave_one_out_provenance'] = subset!=ns
                        fits[key]=q
                elif key in fits:
                    q=fits[key]
                    q['baseline_window'] |= subset==ns
                    q['has_leave_one_out_provenance'] |= subset!=ns
                    q['leave_one_out'] = not q['baseline_window']
    assert fits
    center=ref['intercept']
    ensemble=list(fits.values())
    sy=max(abs(q['intercept']-center)+q['observed_copy_radius'] for q in ensemble)
    at_ref={m:one_fit(values,eps,reference_ns,m) for m in MODELS}
    return dict(central=center,se_residual=ref['se_residual'],systematic=float(sy),
                systematic_1N=float(max(abs(q['intercept']-center)+q['observed_copy_radius'] for q in ensemble if q['model'] in ('M1','M2'))),
                models={m:q['intercept'] if q else None for m,q in at_ref.items()},
                Ns_ref=reference_ns,fit_ns=fit_ns,limited=any(q is None for q in at_ref.values()),
                fixed=False,fits=ensemble,
                window_shift=max([abs(q['intercept']-center) for q in ensemble if q['model']=='M1' and q['baseline_window']]+[0]),
                model_shift=max([abs(q['intercept']-center) for q in at_ref.values() if q]+[0]),
                loo_shift=max([abs(q['intercept']-center) for q in ensemble if q['has_leave_one_out_provenance']]+[0]),
                max_copy_radius=max(q['observed_copy_radius'] for q in ensemble))

def verify():
    ns=list(range(5,11))
    for m,ps in MODELS.items():
        values={n:1.234+sum((i+1)*.2*(8/n)**p for i,p in enumerate(ps)) for n in ns}
        q=one_fit(values,{n:0 for n in ns},ns,m)
        assert abs(q['intercept']-1.234)<1e-10
        # Check exact linear propagation at extremal corners of the input box.
        eps={n:1e-4*(n-4) for n in ns}
        q=one_fit(values,eps,ns,m)
        worst=0.
        for signs in itertools.product([-1,1],repeat=len(ns)):
            changed={n:values[n]+s*eps[n] for n,s in zip(ns,signs)}
            worst=max(worst,abs(one_fit(changed,eps,ns,m)['intercept']-q['intercept']))
        assert abs(worst-q['observed_copy_radius'])<1e-10
    q=extrapolate({n:1+2/n for n in [7,8,9,10]},{},[7,8,9,10])
    assert q['limited'] and set(x['model'] for x in q['fits'])=={'M1','M3'}
    return True
