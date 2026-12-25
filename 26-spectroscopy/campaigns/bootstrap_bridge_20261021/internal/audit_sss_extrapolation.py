"""Read-only audit: SSS subtraction, extrapolation and held-out finite sizes."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
SRC=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/results/blind_v0.3.0_20261021')
SS='1|L0|P+1|b2';VAC='1|L0|P+1|b1'
c=pd.read_csv(SRC/'ope_curves.csv')
q=c[c.source.eq('integer_exact_blind_vectors')&c.route.eq('S')&c['rank'].eq(0)&c.X_blind_name.eq(SS)&c.Z_blind_name.eq(SS)]
assert len(q)==1
r=q.iloc[0]
ns=np.arange(5,11,dtype=float)
beta=-np.array([r[f'lambda_iso_N{int(n)}'] for n in ns])
models={'linear_1N':(1.,),'quadratic_1N':(1.,2.),'cubic_1N':(1.,2.,3.),
        'linear_1sqrtN':(.5,),'quadratic_1sqrtN':(.5,1.),'linear_1N2':(2.,),'linear_1N3':(3.,)}
def fit(n,y,powers):
    X=np.column_stack([np.ones(len(n))]+[(8/n)**p for p in powers])
    b=np.linalg.lstsq(X,y,rcond=None)[0]
    return b,float(np.sqrt(np.mean((y-X@b)**2)))
def predict(n,b,powers):
    return np.column_stack([np.ones(len(n))]+[(8/n)**p for p in powers])@b

fitted=[]
for label,powers in models.items():
    for start in [5,6,7,8]:
        use=ns>=start;dof=int(use.sum())-len(powers)-1
        if dof<1:continue
        b,rmse=fit(ns[use],beta[use],powers)
        fitted.append(dict(model=label,start=start,end=10,n=int(use.sum()),residual_dof=dof,
                           min_two_residual_dof=dof>=2,intercept=float(b[0]),rmse=rmse))
lin=next(x for x in fitted if x['model']=='linear_1N' and x['start']==6)
quad=next(x for x in fitted if x['model']=='quadratic_1N' and x['start']==6)
assert abs(lin['intercept']+r.iso_intercept)<1e-12
assert abs(quad['intercept']+r.iso_quadratic_intercept)<1e-12
holdouts=[]
for label,powers in models.items():
    train=ns<=8
    if train.sum()<len(powers)+1:continue
    b,_=fit(ns[train],beta[train],powers)
    pred=predict(ns[~train],b,powers)
    holdouts.append(dict(model=label,training_sizes=[5,6,7,8],prediction_sizes=[9,10],
                         training_residual_dof=int(train.sum())-len(powers)-1,
                         prediction=pred.tolist(),actual=beta[~train].tolist(),
                         errors=(pred-beta[~train]).tolist(),
                         holdout_rmse=float(np.sqrt(np.mean((pred-beta[~train])**2)))))

# A profile over the correction exponent is a diagnostic, not a theoretical
# determination of the large-N expansion or a bootstrap-target selection.
profiles=[]
for start in [5,6,7]:
    use=ns>=start;best=None
    for p in np.linspace(.1,8.,7901):
        b,rmse=fit(ns[use],beta[use],[p])
        if best is None or rmse<best['rmse']:
            best=dict(start=start,end=10,p=float(p),intercept=float(b[0]),rmse=rmse,
                      exponent_domain=[.1,8.],step=.001)
    profiles.append(best)

raw=pd.read_csv(SRC/'ope_rows_integer_exact.csv')
ld=pd.read_csv(SRC/'normalization_constants.csv').pivot(index='N',columns='quantity',values='value')
connected=[]
for n in range(5,11):
    base=raw[raw.N.eq(n)&raw.sector.eq('s0_s0')&raw.route.eq('S')&raw['rank'].eq(0)]
    s=base[base.X_blind_name.eq(SS)&base.Z_blind_name.eq(SS)].iloc[0]
    v=base[base.X_blind_name.eq(VAC)&base.Z_blind_name.eq(VAC)].iloc[0]
    b1,b2,vac=ld.loc[n,['beta_1','beta_2','O_S_vacuum_expectation']]
    a=b1*(s.me_1-v.me_1);b=b2*(s.me_2-v.me_2)
    rec=-(a+b)
    assert abs(rec-beta[n-5])<1e-10
    connected.append(dict(N=n,first=float(a),second=float(b),beta_recomputed=float(rec),beta_stored=float(beta[n-5]),
                          reconstruction_difference=float(rec-beta[n-5]),vacuum_residual=float(b1*v.me_1+b2*v.me_2-vac)))

report=dict(values=[dict(N=int(n),beta_sss=float(y)) for n,y in zip(ns,beta)],
            frozen_linear_reproduced=lin,frozen_quadratic_reproduced=quad,
            models=fitted,forward_holdout=holdouts,exponent_profiles=profiles,connected_contraction=connected,
            conclusion={'arithmetic_bug_found':False,'pointwise_abs_applied':False,
                        'linear_only_continuum_estimate_reliable':False,
                        'replacement_continuum_estimate_recommended':False,
                        'reason':'model/window sensitivity and small-N-to-larger-N forecast error; no model chosen to match bootstrap',
                        'recommendation':'retain N10 beta_sss and rho_sss; flag N<=10 continuum SSS as not converged rather than assign a new best value'},
            source_hashes={n:hashlib.sha256((SRC/n).read_bytes()).hexdigest() for n in ['ope_curves.csv','ope_rows_integer_exact.csv','normalization_constants.csv']})
(ROOT/'sss_extrapolation_audit.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'models_N6to10':[x for x in fitted if x['start']==6],
                  'holdout':holdouts,'profiles':profiles,
                  'max_subtraction_error':max(abs(x['reconstruction_difference']) for x in connected)},ensure_ascii=False,indent=2))
