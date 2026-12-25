"""Audit existing normalizations; writes only this isolated review directory."""
import json
import math
import hashlib
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
ROOT=Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline')
RES=ROOT/'results/blind_v0.3.4_20261023'
PHYS=ROOT/'inputs/physics_Nle11_20261023'
INPUTS={}


def remember(p):
    p=Path(p)
    INPUTS[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
    return p


def frame(name):
    return pd.read_csv(remember(RES/name),low_memory=False)


# Independent quadrature for the rank-2 STF angular extraction.
x,w=np.polynomial.legendre.leggauss(24)
Q=np.diag([-1.,-1.,2.])/math.sqrt(6)
angular=(3*x*x-1)/math.sqrt(6)
y20=math.sqrt(5/(16*math.pi))*(3*x*x-1)
y00=1/math.sqrt(4*math.pi)
ratio_per_lambda=float(2*math.pi*np.dot(w,y20*angular)/(4*math.pi*y00))
assert abs(np.trace(Q@Q)-1)<1e-14
assert abs(ratio_per_lambda-math.sqrt(2/15))<1e-14
c2=1/ratio_per_lambda
old=math.sqrt(15/8)
assert abs(c2/old-2)<1e-14
G=np.diag([-1.,-1.,-1.,-1.,4.])/math.sqrt(20)
cg_vv_to_tensor=G[-1,-1]
cg_tensor_v_to_v=math.sqrt(5/14)*G[-1,-1]
cg_tensor_tensor_to_tensor=float(np.trace(G@G@G)/math.sqrt(27/20))
assert abs(cg_vv_to_tensor-2/math.sqrt(5))<1e-14
assert abs(cg_tensor_v_to_v-2/math.sqrt(14))<1e-14
assert abs(cg_tensor_tensor_to_tensor-1/math.sqrt(3))<1e-14

ledger=frame('normalization_constants.csv')
const=frame('convention_factors.csv')
allI=frame('ope_rows_integer_exact.csv')
allB=frame('ope_rows_stageB_exact.csv')
curves=frame('ope_curves.csv')
meta={}
ledger_errors=[]
for N in range(5,12):
    o3=tomllib.loads(remember(PHYS/f'N{N}/ope3.toml').read_text(encoding='utf-8'))
    cfg=tomllib.loads(remember(PHYS/f'N{N}/coverage_run.toml').read_text(encoding='utf-8'))
    kk=json.loads(remember(ROOT/f'inputs/kk_export_20261021/export/N{N}/meta.json').read_text())['calibration']
    meta[N]=o3
    vals=ledger[ledger.N.eq(N)].set_index('quantity').value.to_dict()
    expected={'E0':kk['E0'],'alpha':kk['alpha'],'generator_c1':kk['coefficients'][0],
        'generator_c2':kk['coefficients'][1],'Z_phi':o3['phi_normalization'],'Z_T':o3['Z_T'],
        'Z_S_raw':o3['gates']['Z_S_raw'],'beta_1':o3['beta'][0],'beta_2':o3['beta'][1],
        'O_S_vacuum_expectation':o3['vacuum_expectation_Os']}
    for key,v in expected.items():
        ledger_errors.append(abs(vals[key]-v)/max(1.,abs(v)))
    assert o3['gates']['Z_S_raw']==-1.
    assert abs(o3['alpha']-kk['alpha'])<1e-10
    assert abs(o3['E0']-kk['E0'])<1e-10
assert max(ledger_errors)<1e-12

audits=[]
for label,df in [('integer',allI),('stageB',allB)]:
    supported=df[df.cg_status.eq('supported') & df.lambda_iso_signed.notna()].copy()
    wanted_me=[];wanted_z=[]
    for r in supported.itertuples():
        o3=meta[int(r.N)]
        if r.insertion=='gamma2':me=r.me_1;z=abs(o3['phi_normalization'])
        elif r.insertion=='tensorG':me=r.me_1+(-1)**int(r.rank)*r.me_2;z=abs(o3['Z_T'])
        else:
            me=o3['beta'][0]*r.me_1+o3['beta'][1]*r.me_2-o3['vacuum_expectation_Os']*r.overlap_ZX
            if r.X_P*r.Z_P!=1:me=0.
            z=o3['gates']['Z_S_raw']
        wanted_me.append(me);wanted_z.append(z)
    l=supported['rank'].to_numpy(int)
    spin=np.array([math.sqrt(math.prod(range(1,2*j+2,2))/math.factorial(j)) for j in l])
    lm=spin*np.array(wanted_me)/(np.array(wanted_z)*supported.cg_iso.to_numpy())
    err_me=float(np.max(abs(supported.me-np.array(wanted_me))))
    err_z=float(np.max(abs(supported.normalization_Z_used-np.array(wanted_z))))
    err_spin=float(np.max(abs(supported.spin_factor-spin)))
    err_lam=float(np.max(abs(supported.lambda_iso_signed-lm)/np.maximum(1.,abs(lm))))
    assert err_me<1e-9 and err_z<1e-12 and err_spin<1e-12 and err_lam<1e-9
    audits.append(dict(namespace=label,rows=len(supported),max_me_abs_error=err_me,
        max_Z_abs_error=err_z,max_spin_abs_error=err_spin,max_lambda_scaled_error=err_lam))

phi='5|L0|P-1|b1';tau='1|L2|P+1|b1'
stress=allI[allI.route.eq('phi') & allI['rank'].eq(2) & allI.X_blind_name.eq(phi)
    & allI.Z_blind_name.eq(tau) & allI.sector.eq('s0_s0')].sort_values('N')
assert len(stress)==7
rows=[]
for r in stress.itertuples():
    ratio=abs(r.me)/r.normalization_Z_abs
    fH=old*ratio;unitI=c2*ratio;iso=math.sqrt(5)*unitI
    assert abs(iso-r.lambda_blind)<1e-10
    assert abs(r.cg_iso-1/math.sqrt(5))<1e-12
    assert abs(unitI-meta[int(r.N)]['named:phi_phi_stress_canonical'])<1e-10
    rows.append(dict(N=int(r.N),matrix_element_ratio=ratio,old_f_H=fH,
        fixed_component_canonical_I=unitI,unitary_SO5_lambda_iso=iso,
        diagonal_block_beta_conditional=math.sqrt(2/15)*iso,
        current_printed_table_matching=iso/(2*math.sqrt(10)),
        named_canonical_I=meta[int(r.N)]['named:phi_phi_stress_canonical']))
pd.DataFrame(rows).to_csv(OUT/'stress_factor_chain_N5_N11.csv',index=False)

curve=curves[curves.source.eq('integer_exact_blind_vectors') & curves.route.eq('phi')
    & curves['rank'].eq(2) & curves.X_blind_name.eq(phi) & curves.Z_blind_name.eq(tau)].iloc[0]
v=float(curve.iso_intercept)
summary=dict(version='0.3.4',angular_derivation=dict(Q_norm2=float(np.trace(Q@Q)),
    ratio_per_unit_I=ratio_per_lambda,old_factor=old,canonical_I_factor=c2,multiplier=c2/old),
    independent_CG=dict(singlet_vv=1/math.sqrt(5),vv_to_internal_tensor=cg_vv_to_tensor,
        tensor_v_to_v=cg_tensor_v_to_v,tensor_tensor_to_tensor=cg_tensor_tensor_to_tensor),
    ledger_max_scaled_error=max(ledger_errors),normalization_replays=audits,
    main_stress_curve=dict(fit_Ns=curve.iso_fit_Ns,lambda_iso=v,lambda_I=v/math.sqrt(5),
        appendix_f_H=v/(2*math.sqrt(5)),current_table_match=v/(2*math.sqrt(10)),
        bootstrap_beta_if_diagonal_unit_leading=v*math.sqrt(2/15)),
    paper_Ward_arithmetic=dict(delta_phi=.584,printed_f=.121,
        CT_from_printed=(3*.584/(4*.121))**2,reported_CT=6.561,
        CT_if_printed_f_times_sqrt2=(3*.584/(4*.121*math.sqrt(2)))**2),
    convention_factors=const[const.name.isin(['c_2','stress_extra_factor','paper_f_phiphi_stress'])].to_dict('records'),
    sources_sha256=INPUTS,
    limitations=['The bootstrap spin factor is conditional on the documented diagonal-leading block normalization; its implementation was not available on this host.',
        'Finite-size Ward deviations are not removed by changing a convention.',
        'No frozen production file or original numerical result was changed.'])

# Validate the frozen outputs used here, and report their identity.
man=json.loads(remember(RES/'MANIFEST.json').read_text())
for name in ['normalization_constants.csv','convention_factors.csv','ope_rows_integer_exact.csv','ope_rows_stageB_exact.csv','ope_curves.csv']:
    assert hashlib.sha256((RES/name).read_bytes()).hexdigest()==man['outputs'][name]
summary['reviewed_output_manifest_verified']=True
summary['sources_sha256']=INPUTS
(OUT/'normalization_audit.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
print(json.dumps({k:v for k,v in summary.items() if k not in ['sources_sha256','convention_factors']},ensure_ascii=False,indent=2))
print(pd.DataFrame(rows).to_string(index=False))
