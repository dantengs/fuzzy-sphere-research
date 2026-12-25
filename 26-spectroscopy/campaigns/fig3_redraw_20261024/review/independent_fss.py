"""Independent equal-weight log-power fits; no solves, matvecs or inferential errors."""
from pathlib import Path
from decimal import Decimal,localcontext
from collections import Counter
import csv,json,hashlib,math

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT.parent/'fig3_m2_submit_20261023/results_N5_12_all.csv'
RUNNER=ROOT.parent/'fig3_m2_submit_20261023/fig3_m2_runner_v2.jl'
OUT=ROOT/'review';OUT.mkdir(exist_ok=True)
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def write(p,rows):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
raw=read(RAW);assert len(raw)==40
assert len({(int(r['N']),float(r['g'])) for r in raw})==40
fractions=[];maxerr={'A_equals_abs_Q_over_N':0.,'Gamma_A_abs':0.,'Gamma_m2_abs':0.,'SO5sum_abs':0.}
for r in raw:
    n=int(r['N']);a=float(r['A_phi']);m=float(r['m2_component'])
    assert r['status']=='ok' and a>0 and m>0 and math.isfinite(a+m)
    frac=a*a/m;assert -1e-12<=frac<=1+1e-12
    maxerr['A_equals_abs_Q_over_N']=max(maxerr['A_equals_abs_Q_over_N'],abs(a-abs(float(r['Q_amp_raw']))/n))
    maxerr['Gamma_A_abs']=max(maxerr['Gamma_A_abs'],abs(a-math.sqrt(4*math.pi)*abs(float(r['Gamma0_amp']))))
    maxerr['Gamma_m2_abs']=max(maxerr['Gamma_m2_abs'],abs(m-4*math.pi*float(r['Gamma0_norm2'])))
    maxerr['SO5sum_abs']=max(maxerr['SO5sum_abs'],abs(float(r['m2_SO5sum'])-5*m))
    fractions.append({'N':n,'g':r['g'],'g_hex':r['g_hex'],'is_gstar':r['is_gstar'],'A_phi':a,'m2_component':m,'A_squared_over_m2':frac,'m2_minus_A_squared':m-a*a,'sqrtN_m2':math.sqrt(n)*m,'Nquarter_A':n**.25*a})
assert max(maxerr.values())<1e-10
write(OUT/'independent_observable_checks.csv',fractions)

def fit(g,ns,col,tag):
    data=[]
    for n in ns:
        candidates=[r for r in raw if int(r['N'])==n and float(r['g'])==g]
        assert len(candidates)==1,(g,n,len(candidates))
        data.append(candidates[0])
    assert all(r['is_gstar']=='False' for r in data)
    with localcontext() as ctx:
        ctx.prec=60
        xs=[Decimal(n).ln() for n in ns];ys=[Decimal(r[col]).ln() for r in data]
        count=Decimal(len(ns));xb=sum(xs)/count;yb=sum(ys)/count
        slope=sum((x-xb)*(y-yb) for x,y in zip(xs,ys))/sum((x-xb)**2 for x in xs)
        intercept=yb-slope*xb;delta=-slope*(2 if col=='A_phi' else 1)
        residual=[y-intercept-slope*x for x,y in zip(xs,ys)]
        rms=(sum(v*v for v in residual)/count).sqrt()
        maxrel=max(abs(v.exp()-1) for v in residual)
    return {'g':g,'observable':col,'window':tag,'Ns':';'.join(map(str,ns)),'n_points':len(ns),'n_parameters':2,'residual_df':len(ns)-2,'Delta_effective':float(delta),'log_intercept':float(intercept),'log_slope':float(slope),'rms_log_residual':float(rms),'max_relative_residual':float(maxrel),'weighting':'equal weight in natural-log observation','interpretation':'finite-window effective exponent; residuals are deterministic, not statistical errors'}

fits=[]
for g in [.885,.895,.9,.905]:
    for tag,ns in [('N5-9',[5,6,7,8,9]),('N6-9',[6,7,8,9]),('N7-9_diagnostic',[7,8,9])]:
        for col in ['m2_component','A_phi']:fits.append(fit(g,ns,col,tag))
for col in ['m2_component','A_phi']:fits.append(fit(.9,[5,6,7,8,9,11],col,'N5-9_plus_N11_extension'))
write(OUT/'independent_fit_results.csv',fits)
summary=[]
for g in [.885,.895,.9,.905]:
    for col in ['m2_component','A_phi']:
        select=[r for r in fits if r['g']==g and r['observable']==col and not r['window'].endswith('extension')]
        ds=[r['Delta_effective'] for r in select];main=next(r['Delta_effective'] for r in select if r['window']=='N5-9')
        summary.append({'g':g,'observable':col,'Delta_main_N5_9':main,'Delta_window_min':min(ds),'Delta_window_max':max(ds),'window_spread':max(ds)-min(ds),'windows':'N5-9;N6-9;N7-9 diagnostic','range_is_not_1sigma':True,'N11_extension_in_range':False})
write(OUT/'independent_window_sensitivity.csv',summary)
report={'raw_sha256':sha(RAW),'runner_sha256':sha(RUNNER),'rows':40,'rows_by_N':dict(Counter(r['N'] for r in raw)),'finite_positive_observables_all':True,'normalization_max_abs_errors':maxerr,'spectral_fraction_min':min(r['A_squared_over_m2'] for r in fractions),'spectral_fraction_max':max(r['A_squared_over_m2'] for r in fractions),'fits':26,'fit_method':'60-digit Decimal logs and centered ordinary least squares, equal log-space weights, two free parameters','g0p9_fits':[r for r in fits if r['g']==.9],'Cauchy_Schwarz_all40':True,'fixed_g_exact_equality':True,'gstar_points_excluded_all_fits':True,'N11_extension_only_at_g0p9':True,'no_statistical_errors_computed':True,'no_continuum_stability_claim':True}
(OUT/'FSS_REVIEW_CHECKS.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps({'g0p9_fits':report['g0p9_fits'],'fractions':[report['spectral_fraction_min'],report['spectral_fraction_max']],'normalization_errors':maxerr},indent=2))
