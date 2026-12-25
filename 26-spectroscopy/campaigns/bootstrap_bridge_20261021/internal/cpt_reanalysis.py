"""CPT-motivated finite-window sensitivity study, independent of bootstrap OPE targets.

All numerical fits use frozen v0.3.0 data. Finite-N spectral dimensions are
labelled exponent proxies, not known exact CFT dimensions. No model is selected
by proximity to a bootstrap OPE. No continuum error bar is inferred from OLS.
"""
from pathlib import Path
import csv, json, hashlib
import numpy as np

ROOT=Path(__file__).resolve().parent
PIPE=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline')
SRC=PIPE/'results/blind_v0.3.0_20261021'
a=json.loads((ROOT/'conversion_analysis.json').read_text(encoding='utf-8'))
desc=json.loads((ROOT/'cpt_descendant_measurement.json').read_text(encoding='utf-8'))
spectra=list(csv.DictReader((PIPE/'results/blind_v0.3.0_20261021_tables/T1_primary_spectrum.csv').open(encoding='utf-8-sig')))
S=next(r for r in spectra if r['blind_name']=='1|L0|P+1|b2')
Sp=next(r for r in spectra if r['blind_name']=='1|L0|P+1|b3')
T=next(r for r in spectra if r['blind_name']=='14|L0|P+1|b1')
Tp=next(r for r in spectra if r['blind_name']=='14|L0|P+1|b2')
N=np.arange(5,11,dtype=float)
C=np.array([m['C'] for m in desc['measurements']])
channels=['svv','vvt','sss','stt','ttt']
free_beta={'svv':np.sqrt(2/5),'vvt':14**.25*np.sqrt(2/5),'sss':np.sqrt(8/5),'stt':np.sqrt(8/5),'ttt':np.sqrt(54/5)*14**(-.25)}
models=[]
for anchor in [8,9,10]:
    DS=float(S[f'Delta_N{anchor}']);DP=float(Sp[f'Delta_N{anchor}'])
    for label,p in [('CPT_H_Sprime',(DP-3)/2),('CPT_operator_Sprime_gap',(DP-DS)/2)]:
        models.append(dict(name=f'{label}_anchorN{anchor}',family=label,powers=[1.,p],anchor_N=anchor,
                           dimension_input_S=DS,dimension_input_Sprime=DP,
                           status='conditional_spectral_exponent_proxy_with_retuned_relevant_direction'))
models += [dict(name='old_linear_1N',family='old_linear_1N',powers=[1.],status='reference_only'),
           dict(name='curvature_S_vs_descendant',family='curvature_S',powers=[1.,(float(S['Delta_N10'])-1)/2],
                status='competing_residual_relevant_curvature_scenario_not_certified_by_tuning'),
           dict(name='walking_linearized_plus_curvature',family='walking',powers=None,
                status='local_running_model_no_infinity_limit')]

def models_for_channel(channel):
    # A T insertion has its own higher-primary gap; it must not inherit the S gap.
    out=json.loads(json.dumps(models))
    for m in out:
        if m['family']=='CPT_operator_Sprime_gap' and channel in ['vvt','ttt']:
            k=m['anchor_N']
            m['powers'][1]=(float(Tp[f'Delta_N{k}'])-float(T[f'Delta_N{k}']))/2
            m['family']='CPT_operator_Tprime_gap'
            m['name']=f'CPT_operator_Tprime_gap_anchorN{k}'
            m['dimension_input_T']=float(T[f'Delta_N{k}'])
            m['dimension_input_Tprime']=float(Tp[f'Delta_N{k}'])
            del m['dimension_input_S'],m['dimension_input_Sprime']
    return out

def design(n,model):
    if model['family']=='walking':
        return np.column_stack([np.ones(len(n)),np.log(n/8),8/n])
    return np.column_stack([np.ones(len(n))]+[(8/n)**p for p in model['powers']])

def fit(n,y,model):
    X=design(n,model)
    b,_,rank,_=np.linalg.lstsq(X,y,rcond=None)
    if rank!=X.shape[1]:raise ValueError('rank deficient')
    residual=y-X@b
    return dict(coefficients=b.tolist(),coefficient_convention='scaled_basis_(8/N)^p_or_log(N/8)',
                intercept=None if model['family']=='walking' else float(b[0]),
                reference_N8=None if model['family']!='walking' else float(b[0]+b[2]),
                rmse=float(np.sqrt(np.mean(residual**2))),residual_dof=len(n)-X.shape[1],
                condition_number_scaled_basis=float(np.linalg.cond(X)))

results=[]
for channel in channels:
    lead=a['leading'][channel]
    raw=np.array([lead['factor']*lead['source'][f'lambda_iso_N{int(n)}'] for n in N])
    options=[('raw',raw)]
    if channel in ['svv','sss','stt']:
        options.append(('conditional_descendant_corrected',raw/C))
    for data_variant,y in options:
        for model in models_for_channel(channel):
            for first,last in [(6,10),(5,10),(5,9),(7,10)]:
                mask=(N>=first)&(N<=last)
                fitted=fit(N[mask],y[mask],model)
                results.append(dict(channel=channel,data_variant=data_variant,model=model,
                                    sizes=N[mask].astype(int).tolist(),**fitted,
                                    inference='no_statistical_confidence_claim'))

holdout=[]
for channel in channels:
    lead=a['leading'][channel]
    y=np.array([lead['factor']*lead['source'][f'lambda_iso_N{int(n)}'] for n in N])
    for model in models_for_channel(channel):
        if model.get('anchor_N',10)!=10:continue
        for last_train in [8,9]:
            train=N<=last_train;test=~train
            fitted=fit(N[train],y[train],model)
            prediction=design(N[test],model)@np.array(fitted['coefficients'])
            holdout.append(dict(channel=channel,model=model['name'],train=N[train].astype(int).tolist(),
                                test=N[test].astype(int).tolist(),training_residual_dof=fitted['residual_dof'],
                                exponents_fixed_before_fit=True,
                                dimension_anchor_uses_N10_spectrum=model['family'] not in ['old_linear_1N','walking'],
                                validation_scope='OPE_only_holdout_not_independent_holdout_of_the_full_spectrum_plus_OPE_procedure',
                                predicted=prediction.tolist(),actual=y[test].tolist(),
                                rmse=float(np.sqrt(np.mean((prediction-y[test])**2)))))

summary=[]
for channel in channels:
    def subset(variant):
        return [r for r in results if r['channel']==channel and r['data_variant']==variant
                and r['model']['family'] in ['CPT_H_Sprime','CPT_operator_Sprime_gap','CPT_operator_Tprime_gap']
                and r['residual_dof']>=2]
    un=subset('raw');co=subset('conditional_descendant_corrected')
    mains=[r for r in un if r['sizes']==[6,7,8,9,10] and r['model']['anchor_N']==10]
    curv=next(r for r in results if r['channel']==channel and r['data_variant']=='raw'
              and r['model']['family']=='curvature_S' and r['sizes']==[6,7,8,9,10])
    h=next(r for r in mains if r['model']['family']=='CPT_H_Sprime')
    op=next(r for r in mains if r['model']['family'].startswith('CPT_operator_'))
    summary.append(dict(channel=channel,beta_N10=a['leading'][channel]['ten'],old_linear_intercept=a['leading'][channel]['inf'],
                        conditional_CPT_H_intercept=h['intercept'],conditional_CPT_gap_intercept=op['intercept'],
                        conditional_CPT_window_and_anchor_min=min(r['intercept'] for r in un),
                        conditional_CPT_window_and_anchor_max=max(r['intercept'] for r in un),
                        descendant_diagnostic_min=min(r['intercept'] for r in co) if co else None,
                        descendant_diagnostic_max=max(r['intercept'] for r in co) if co else None,
                        residual_relevant_curvature_intercept=curv['intercept'],
                        analytic_free_denominator=float(free_beta[channel]),
                        CPT_H_condition_number=h['condition_number_scaled_basis'],
                        continuum_status='not_established_CPT_scenarios_only',
                        sensitivity_definition='deterministic_window_anchor_model_range_not_confidence_interval'))

collinearity=[]
for model in models:
    X=design(N[N>=6],model)
    collinearity.append(dict(model=model['name'],condition=float(np.linalg.cond(X)),
                            correlation=float(np.corrcoef(X[:,1],X[:,2])[0,1]) if X.shape[1]==3 else None))
report=dict(sources=[dict(title='Improving 3d Ising OPE Coefficients with Fuzzy Sphere Conformal Generators',
                          authors='Giulia Fardelli, A. Liam Fitzpatrick, Emanuel Katz',year=2026,
                          url='https://arxiv.org/html/2602.04958v1',sections='2.1,4,Appendix A; equations 2.8,4.6,4.9,4.12'),
                     dict(title='Exact Diagonalization, Matrix Product States and Conformal Perturbation Theory Study of a 3D Ising Fuzzy Sphere Model',
                          authors='Andreas M. Laeuchli, Loic Herviou, Patrick H. Wilhelm, Slava Rychkov',year=2025,
                          url='https://arxiv.org/html/2504.00842v2',sections='3,5.5.1,6,7; equations 37,38'),
                     dict(title='The SO(5) Deconfined Phase Transition under the Fuzzy Sphere Microscope',
                          authors='Zheng Zhou, Liangdong Hu, W. Zhu, Yin-Chen He',year=2023,
                          url='https://arxiv.org/html/2306.16435',sections='II.3,III.5; equations 15,21,24')],
            normalization='bootstrap beta convention, common fixed S phase; same data as earlier comparison',
            spectrum_exponents_are_finite_N_proxies_not_true_CFT_dimensions=True,
            model_selection_did_not_use_bootstrap_OPE=True,
            central_conditional_function='beta_i(N)=beta_i0+a_i/N+b_i*N^(-p), p=(Delta_irr-3)/2 or (Delta_higher-Delta_insert)/2',
            complete_organizing_function='[F0+sum_i A_i u_i(N)+sum_A B_A N^(-(Delta_A-Delta_O)/2)+...]/[1+d_O/N+...]',
            assumptions_for_finite_intercept=['a real CFT fixed point exists','retuning suppresses the relevant running direction with nonzero diagnostic sensitivity','retained terms dominate the range'],
            measured_descendant_diagnostic=desc,results=results,holdout=holdout,collinearity=collinearity,summary=summary,
            caution='No finite-intercept model certifies a continuum CFT. Walking local fits have no infinity value. Small OLS residuals do not measure truncation or state errors.',
            hashes={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [SRC/'ope_curves.csv',PIPE/'results/blind_v0.3.0_20261021_tables/T1_primary_spectrum.csv',ROOT/'cpt_descendant_measurement.json']})
(ROOT/'cpt_reanalysis.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'summary':summary,'SSS_holdout':[r for r in holdout if r['channel']=='sss']},ensure_ascii=False,indent=2))
