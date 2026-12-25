"""Independent stable-row profile replay using a different positive-p basis.

Does not import main analysis or free_power. No source/output workbooks edited.
"""
from pathlib import Path
from collections import Counter
import json,hashlib,math
import numpy as np
from scipy.linalg import lstsq
from scipy.optimize import minimize_scalar
from scipy.special import exprel
import mpmath as mp
mp.mp.dps=55
P=Path(__file__).resolve().parent
A=json.loads((P/'analysis.json').read_text(encoding='utf-8'))
I=json.loads((P/'inputs.json').read_text(encoding='utf-8'))
assert hashlib.sha256((P/'inputs.json').read_bytes()).hexdigest()==A['inputs_sha256']
assert hashlib.sha256((P/'protocol.json').read_bytes()).hexdigest()==A['protocol_sha256']
byid={s['id']:s for s in I['series']}
stable=[r for r in A['results'] if r['stable']]
assert len(stable)==5
max_a=max_radius=max_cv=0.;profiles=[];windows=0
def matrix(ns,p,kind,ref):
    t=np.log(ref/np.asarray(ns,float));x=np.exp(t)
    if kind=='F3':return np.column_stack((np.ones(len(x)),np.exp(p*t)))
    # Different p=1-regular basis: (x^p-x)/(p-1) -> x log x.
    return np.column_stack((np.ones(len(x)),x,x*t*exprel((p-1)*t)))
def solve(ns,y,p,kind,ref):
    X=matrix(ns,p,kind,ref);coeff=lstsq(X,y,lapack_driver='gelsy')[0]
    pinv=lstsq(X,np.eye(len(ns)),lapack_driver='gelsy')[0]
    residual=np.asarray(y)-X@coeff
    return float(coeff[0]),float(residual@residual),float(np.linalg.norm(pinv[0])),pinv[0]
for r in stable:
    src=byid[r['id']];yy=dict(zip(src['ns'],src['y']));ee=dict(zip(src['ns'],src['eps']))
    assert len(src['ns'])==7
    for f in r['fits']:
        if f['df']<2:continue
        ns=f['ns'];y=np.array([yy[n] for n in ns]);eps=np.array([ee[n] for n in ns]);ref=f['Nref']
        if f['model'].startswith('M'):
            X=mp.matrix([[mp.mpf(1)]+[(mp.mpf(str(ref))/n)**mp.mpf(str(p)) for p in f['powers']] for n in ns])
            sol,_=mp.qr_solve(X,mp.matrix([mp.mpf(str(v)) for v in y]));res=mp.matrix([mp.mpf(str(v)) for v in y])-X*sol
            rms=mp.sqrt(mp.fsum(v*v for v in res)/len(y));lim=2*rms+max(max(eps),1e-10*max(1,max(abs(y))))
            cov=(X.T*X)**-1
            radius=mp.sqrt((len(y)*lim**2-mp.fsum(v*v for v in res))*cov[0,0])
            max_a=max(max_a,abs(float(sol[0])-f['a']))
            max_radius=max(max_radius,abs(float(sol[0]-radius)-f['profile']['a_envelope'][0]),abs(float(sol[0]+radius)-f['profile']['a_envelope'][1]))
            # Fixed-model LOO independently QR solved; no full-data parameter reuse.
            for fold in f['CV']['folds']:
                tr=fold['train_ns'];XT=mp.matrix([[mp.mpf(1)]+[(mp.mpf(str(ref))/n)**mp.mpf(str(p)) for p in f['powers']] for n in tr])
                cf,_=mp.qr_solve(XT,mp.matrix([mp.mpf(str(yy[n])) for n in tr]))
                test=fold['held_out_N'];pred=mp.fsum(v*c for v,c in zip([mp.mpf(1)]+[(mp.mpf(str(ref))/test)**mp.mpf(str(p)) for p in f['powers']],cf))
                max_cv=max(max_cv,abs(float(pred)-fold['prediction']))
            continue
        if not f['adequate_predictive'] or not f['finite_profile']:continue
        ahat,sse,wnorm,h=solve(ns,y,f['p'],f['model'],ref)
        max_a=max(max_a,abs(ahat-f['a']))
        rmslim=f['profile']['RMSE_limit'];rsslim=len(y)*rmslim*rmslim
        # Validate profile thresholds and coefficient slack, not just best a(p).
        best_floor=max(max(eps),1e-10*max(1,max(abs(y))))
        assert abs(rmslim-(2*math.sqrt(sse/len(y))+best_floor))<2e-12
        envelope=[]
        def limits(p):
            aa,ss,ww,_=solve(ns,y,p,f['model'],ref)
            if ss>rsslim*(1+1e-6):return None
            rad=math.sqrt(max(0,rsslim-ss))*ww
            return aa-rad,aa+rad
        for lo,hi in f['profile']['p_intervals']:
            assert lo>0
            grid=np.linspace(lo,hi,2001)
            vals=[limits(p) for p in grid]
            envelope.extend(v for v in vals if v is not None)
            for side,sign in [(0,1),(1,-1)]:
                candidates=[j for j in range(1,len(grid)-1) if vals[j] is not None and vals[j-1] is not None and vals[j+1] is not None and sign*vals[j][side]<=min(sign*vals[j-1][side],sign*vals[j+1][side])]
                for j in candidates:
                    def obj(p):
                        z=limits(p);return sign*z[side] if z is not None else np.inf
                    opt=minimize_scalar(obj,bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':1e-11})
                    if opt.success and limits(opt.x) is not None:envelope.append(limits(opt.x))
        checked=[min(v[0] for v in envelope),max(v[1] for v in envelope)]
        stored=f['profile']['a_envelope'];difference=max(abs(x-y) for x,y in zip(checked,stored))
        profiles.append(dict(id=r['id'],model=f['model'],start=f['window_start'],independent_envelope=checked,stored_envelope=stored,max_difference=difference))
        # Record every discrepancy before deciding whether it affects final pools.
        # Each stored free-CV p independently solves its own training linear problem.
        for fold in f['CV']['folds']:
            if fold['p']<=0:continue
            tr=fold['train_ns'];reftr=math.exp(np.mean(np.log(tr)))
            X=matrix(tr,fold['p'],f['model'],reftr);coef=lstsq(X,[yy[n] for n in tr],lapack_driver='gelsy')[0]
            pred=float((matrix([fold['held_out_N']],fold['p'],f['model'],reftr)@coef)[0])
            max_cv=max(max_cv,abs(pred-fold['prediction']))
        windows+=1
assert max_a<1e-8 and max_radius<1e-8 and max_cv<1e-8

# Replay final pooling and report blanks for every series from stored fits.
max_pool=0.
def finite(v):return v is not None and np.isfinite(v)
def best(f):return finite(f.get('a')) and (f['model'].startswith('M') or (f.get('finite_limit') and f['p']>0 and not f['search']['boundary_best']))
def bounds(f):
    z=f.get('profile') or {};v=z.get('a_envelope')
    if not v or not all(finite(x) for x in v):return None
    e=f.get('copy_radius') or 0;return [v[0]-e,v[1]+e]
def bad(f):
    p=f.get('profile') or {}
    return not best(f) or p.get('accepts_negative') or p.get('accepts_zero') or p.get('reaches_boundary') or bounds(f) is None
for r in A['results']:
    pool=[]
    for f in r['fits']:
        if f['df']>=2 and f['adequate_predictive']:
            if not f['model'].startswith('M') and bad(f):continue
            z=bounds(f)
            if z:pool.extend(z)
            pool.extend(d['intercept'] for d in f['CV']['folds'] if d['best_convergent'] and finite(d['intercept']))
        elif f['model']=='F4' and f['df']==1 and best(f):pool.append(f['a'])
    actual=[min(pool),max(pool)] if pool else [None,None]
    assert actual==r['diagnostic_envelope'],r['id']
    if not r['stable']:assert r['central'] is None and r['systematic'] is None
    else:
        mid=sum(actual)/2;rad=(actual[1]-actual[0])/2
        assert mid==r['central'] and rad==r['systematic']
        assert rad/max(abs(mid),abs(r['y_N11']),np.ptp(byid[r['id']]['y']),1e-12)<=.05
        if r['kind']=='OPE':assert actual[0]>=0
        if r['kind']=='spectrum':assert r['metadata']['category']=='D'
op=[r for r in stable if r['kind']=='OPE'];ratio=math.sqrt(14/5)
for key in ('central','systematic'):
    assert abs(op[1][key]/op[0][key]-ratio)<1e-8
profile_error=max(q['max_difference'] for q in profiles)
report=dict(verdict=('PASS stable-row profiles and all-series pool arithmetic' if profile_error<2e-6 else 'profile-envelope edge-cell extrema require refinement; other arithmetic passes'),stable_records=[r['id'] for r in stable],
 maximum_free_profile_endpoint_difference=profile_error,
 independent_positive_p_profile_windows=windows,profile_checks=profiles,
 maximum_fixed_or_free_best_intercept_difference=max_a,maximum_fixed_profile_endpoint_difference=max_radius,
 maximum_refitted_fold_prediction_difference_at_saved_free_p=max_cv,
 all_series_pools_replayed=len(A['results']),unreliable_and_insufficient_final_limits_blank=True,
 independent_OPE_structures=1,stable_spectrum_rows_are_all_descendants=True,
 limitations=['Free-CV linear refits were independently solved at stored fold-specific p; optimizer global optimality is additionally reviewed by the free-power engine reviewer.',
 'Envelope is conditional on declared models/windows and operational residual tolerances, not a confidence interval or a guarantee on the true continuum limit.'])
(P/'independent_final_review.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in report.items() if k!='profile_checks'},ensure_ascii=False,indent=2))
