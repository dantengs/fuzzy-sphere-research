"""Independent 50-digit QR arithmetic check of stored CPT scenario fits."""
from pathlib import Path
import json, math
import mpmath as mp
mp.mp.dps=50
P=Path(__file__).resolve().parent
R=json.loads((P/'cpt_reanalysis.json').read_text(encoding='utf-8'))
A=json.loads((P/'conversion_analysis.json').read_text(encoding='utf-8'))
C={m['N']:mp.mpf(str(m['C'])) for m in R['measured_descendant_diagnostic']['measurements']}
def row(n,model):
    n=mp.mpf(n)
    return [mp.mpf(1),mp.log(n/8),8/n] if model['family']=='walking' else [mp.mpf(1)]+[(8/n)**mp.mpf(str(p)) for p in model['powers']]
def value(ch,n,variant='raw'):
    q=A['leading'][ch];x=mp.mpf(str(q['factor']))*mp.mpf(str(q['source'][f'lambda_iso_N{n}']))
    return x/C[n] if variant=='conditional_descendant_corrected' else x
maxcoef=maxrmse=maxhold=0.
for r in R['results']:
    X=mp.matrix([row(n,r['model']) for n in r['sizes']]);y=mp.matrix([value(r['channel'],n,r['data_variant']) for n in r['sizes']])
    b,_=mp.qr_solve(X,y)
    err=max(abs(float(v)-w) for v,w in zip(b,r['coefficients']));maxcoef=max(maxcoef,err)
    rmse=mp.sqrt(mp.fsum(v*v for v in y-X*b)/len(y));maxrmse=max(maxrmse,abs(float(rmse)-r['rmse']))
    assert r['residual_dof']==len(y)-len(b)
    assert err<2e-9
    if r['model']['family']=='walking':assert r['intercept'] is None
    else:assert abs(float(b[0])-r['intercept'])<2e-9
for h in R['holdout']:
    model=next(r['model'] for r in R['results'] if r['channel']==h['channel'] and r['model']['name']==h['model'])
    X=mp.matrix([row(n,model) for n in h['train']]);y=mp.matrix([value(h['channel'],n) for n in h['train']]);b,_=mp.qr_solve(X,y)
    pred=[mp.fsum(x*c for x,c in zip(row(n,model),b)) for n in h['test']]
    maxhold=max(maxhold,max(abs(float(x)-z) for x,z in zip(pred,h['predicted'])))
    rmse=mp.sqrt(mp.fsum((p-value(h['channel'],n))**2 for p,n in zip(pred,h['test']))/len(pred))
    assert abs(float(rmse)-h['rmse'])<2e-9
for q in R['summary']:
    sub=[r for r in R['results'] if r['channel']==q['channel'] and r['data_variant']=='raw' and r['residual_dof']>=2 and r['model']['family'].startswith('CPT_')]
    assert q['conditional_CPT_window_and_anchor_min']==min(r['intercept'] for r in sub)
    assert q['conditional_CPT_window_and_anchor_max']==max(r['intercept'] for r in sub)
out=dict(verdict='arithmetic_pass; conditional_scenarios_not_continuum_uncertainty',
 fits_checked=len(R['results']),holdouts_checked=len(R['holdout']),precision_decimal_digits=50,
 independent_solver='mpmath QR, reconstructed matrices and input data',maximum_coefficient_difference=maxcoef,
 maximum_RMSE_difference=maxrmse,maximum_holdout_prediction_difference=maxhold,
 qualifications=['Window/anchor ranges exclude curvature and descendant scenarios; they are not full theory or continuum error bounds.',
 'The exponent anchors are finite-N spectral proxies, not independently established asymptotic dimensions.',
 'The measured descendant correction retains non-negligible state/generator errors and changes common S-channel factors only.',
 'N10 spectrum enters some OPE holdout exponent choices; those are not full-pipeline holdouts.',
 'The three-parameter bases are highly collinear; small fit residuals do not validate their N=infinity intercepts.'],
 minor_metadata_issue='dimension_anchor_uses_N10_spectrum is set True even for old_linear_1N and walking models that do not use spectral dimensions; set False for those models. This does not affect numbers.')
(P/'cpt_refit_independent_review.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(out,ensure_ascii=False,indent=2))
