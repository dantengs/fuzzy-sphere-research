"""Check the tensor/spherical factor and create a separately labelled corrected view.
Historical data are never overwritten. No ED or physical operator action.
"""
from pathlib import Path
import math,csv,json,hashlib
import numpy as np
BASE=Path(__file__).resolve().parent;ROOT=BASE.parents[1]
Q=np.diag([-1.,-1.,2.])/math.sqrt(6)
assert abs(float(np.trace(Q@Q))-1)<1e-14
assert abs(math.sqrt(8/27)*3/4-1/math.sqrt(6))<1e-14
# Integral of (3 cos(theta)^2-1)^2 over S2 =16 pi/5.
integral=16*math.pi/5
y2_pref=math.sqrt(5/(16*math.pi));y0_integral=math.sqrt(4*math.pi)
ratio_per_lambda=y2_pref*integral/(math.sqrt(6)*y0_integral)
assert abs(ratio_per_lambda-math.sqrt(2/15))<1e-14
old_pref=math.sqrt(15/8);new_pref=1/ratio_per_lambda
assert abs(new_pref/old_pref-2)<1e-14
raw=ROOT/'analysis/n12_deeper_20261012/source/results/full_post/ope_raw.csv'
with raw.open(encoding='utf-8-sig') as f:row=next(r for r in csv.DictReader(f) if r['channel']=='phi_phi_stress')
amp=float(row['signed_amplitude_arbitrary_state_phase']);norm=float(row['phi_normalization'])
r=abs(amp)/norm;old=old_pref*r;corrected=new_pref*r
assert abs(old-float(row['finite_N_estimate']))<1e-14
archive=ROOT/'.agent-worktrees/ope-extrapolation-20260925/review/ope_extrapolation_20260925/input_points.csv'
with archive.open(encoding='utf-8-sig') as f:series=[s for s in csv.DictReader(f) if s['channel']=='phi_phi_stress']
records=[dict(N=int(s['N']),g=float(s['g']),source_fH=float(s['value']),canonical_I_lambda=2*float(s['value']),factor=2,
    source_sha256=s['source_sha256'],scope='historical_same_point_fH_to_canonical_I_conversion_not_new_fit') for s in series]
records.append(dict(N=12,g=1.0092383457693275,source_fH=old,canonical_I_lambda=corrected,factor=2,
    source_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),scope='Job3285_raw_leading_stress_same_wavefunctions'))
recent=[]
for N in range(5,10):
    source=ROOT/f'review/cov_n5_n9_20261012/evidence/new/N{N}/ope/ope_integer.csv'
    with source.open(encoding='utf-8-sig') as f:s=next(s for s in csv.DictReader(f) if s['basis']=='raw' and s['channel']=='phi_phi_stress')
    assert abs(float(s['factor'])-old_pref)<1e-14
    rr=abs(float(s['signed_amplitude_arbitrary_state_phase']))/float(s['phi_normalization'])
    assert abs(rr*old_pref-float(s['finite_N_estimate']))<1e-13
    # g from this exact fresh producer, not rounded historical g.
    import tomllib
    opmeta=tomllib.loads((source.parent/'ope.toml').read_text(encoding='utf-8-sig'))
    recent.append(dict(N=N,g=opmeta['g'],source_fH=float(s['finite_N_estimate']),canonical_I_lambda=rr*new_pref,factor=2,
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),scope='fresh_Tcc_20261012_same_spherical_factor_conversion'))
with (BASE/'stress_fH_to_canonical_I_recent_N5_N9.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,list(recent[0]));w.writeheader();w.writerows(recent)
with (BASE/'stress_fH_to_canonical_I_N5_N12.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,list(records[0]));w.writeheader();w.writerows(records)
# The two Ward equations are identical under the convention conversion.
delta=.585;printed=.121
ct_fH=(3*delta/(4*printed))**2;ct_I=(3*delta/(2*(2*printed)))**2
assert abs(ct_fH-ct_I)<1e-13
receipt=dict(status='passed_tensor_normalization_and_numeric_replay',conversion_factor=2,
    old_spherical_factor=old_pref,canonical_I_spherical_factor=new_pref,ratio_per_canonical_lambda=ratio_per_lambda,
    N12_matrix_amplitude=amp,N12_phi_normalization=norm,N12_raw_ratio=r,N12_old_fH=old,N12_canonical_I_lambda=corrected,
    convention='tensor two point I_STF rather than H^2=x^4(zIz)^2/4; three point uses V^2 with unchanged V',
    operator_rescaling='T_canonical_I=2*T_H',Thomas_derivative_component_factor=1.5,paper_state_alpha=math.sqrt(8/27),
    normalized_state='Q=diag(-1,-1,2)/sqrt6',
    source_equations=['2306.16435 C1 C4 C6 C11 C15 C17 C21','2303.08844 S11-S17'],
    sources=['https://arxiv.org/pdf/2306.16435#page=14','https://arxiv.org/pdf/2306.16435#page=17','https://arxiv.org/pdf/2303.08844#page=7'],
    printed_paper_CT_test=dict(delta_phi=delta,tableIII_fH=printed,CT_from_fH=ct_fH,CT_from_consistently_converted_lambda=ct_I,reported_CT=6.561,
      conclusion='published_TableIII_CT_inconsistency_remains_after_consistent_factor2_conversion'),
    bootstrap_scope='2606.09985 stress convention inferred from footnote canonical-I Ward equation; AppendixA omits explicit stress two-point equation',
    fresh_N5_N9_all_use_old_prefactor=True,fresh_N5_N9_converted_rows=recent,
    original_data_modified=False)
(BASE/'factor_verification.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:receipt[k] for k in ['status','conversion_factor','N12_old_fH','N12_canonical_I_lambda','old_spherical_factor','canonical_I_spherical_factor']},indent=2))
