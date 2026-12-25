import sys, json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
import pandas as pd
SRC=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline')
OUT=Path(__file__).parent
sys.path.insert(0,str(SRC))
from blindpd import ope_exact as ox

def repro(eps, use_norm):
    x=np.array([0.,0.,1.]); z=np.array([np.sqrt(1-eps**2),eps,0.]); T=np.array([[1.,0.],[0.,0.],[0.,1.]])
    edge=dict(name='half_gamma2_L0',insertion='gamma2',rank=0,Ms=[np.array([[1.],[0.]])],scols=[1])
    src=dict(label='x',c2=0,P=1,Delta=1.,vec=x)
    prim=[dict(L=0,C2=0,P=1,Delta=1.,phys_id='x',vec=x),dict(L=0,C2=2,P=-1,Delta=2.,phys_id='z',vec=z)]
    norms={('half',5,'gamma2',0,1):(np.diag([1000001.,0.]),np.diag([1.,0.]),1)} if use_norm else None
    if use_norm == 'nan':
        norms[('half',5,'gamma2',0,1)][0][0,0]=np.nan
    with patch.object(ox,'stageb_edges',return_value=[edge]),patch.object(ox,'stageb_source_order',return_value=({0:'x'},[src])),patch.object(ox,'stageb_target_basis',return_value=(T,['z0','x'])):
        rows,reg,order=ox.recontract_stageb(5,SimpleNamespace(),SimpleNamespace(beta=[1.,0.],vac=0.),prim,pd.DataFrame(),{('gamma2','half',0,0,2):[1.],'__signed__':{}},{('gamma2',0):1.},{(5,'gamma2'):1.},6.,'half',imagenorm=norms,imagenorm_sector='half')
    row=next(r for r in rows if r['Z_phys_id']=='z')
    return {**{k:row[k] for k in ['target_span_residual','contraction_status','truncation_bound_me','truncation_rel_bound','me']},'actual_me':float(z@np.array([1.,1000.,0.])),'actual_absolute_error':1000*eps}
result={'small_residual_with_valid_gram':repro(5e-5,True),'missing_gram':repro(.2,False),'nan_gram':repro(.2,'nan')}
assert result['small_residual_with_valid_gram']['contraction_status']=='exact_in_saved_span'
assert result['small_residual_with_valid_gram']['truncation_bound_me']==0.
assert result['missing_gram']['contraction_status']=='truncated_certified'
assert result['missing_gram']['truncation_rel_bound']==0.
BASE=Path(r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090')
s=pd.read_csv(BASE/'ope_rows_stageB_exact.csv')
s=s[s.contraction_status.eq('exact_in_saved_span') & s.target_span_residual.gt(1e-12)].copy()
s['unzeroed_bound_me']=np.sqrt(s.target_span_residual)*s.truncation_out_image_norm
s['unzeroed_relative_bound']=s.unzeroed_bound_me/s.me.abs()
s['unzeroed_bound_lambda']=s.unzeroed_bound_me*s.spin_factor/(s.normalization_Z_abs*s.cg_iso.abs())
i=pd.read_csv(BASE/'ope_rows_integer_exact.csv')
c=pd.read_csv(BASE/'ope_curves.csv')
keys=['route','rank','X_track','Z_track']
s['curve_uses_11ext']=False
for idx,r in s.iterrows():
    same=i[i.N.eq(r.N) & i.publishable]
    cv=c[c.source.eq('integer_exact_blind_vectors')]
    for k in keys:
        same=same[same[k].eq(r[k])];cv=cv[cv[k].eq(r[k])]
    chosen=same.assign(priority=same.sector.map(lambda x: 0 if x=='s0_s0' else (2 if x=='s1_s1_ext' else 1))).sort_values('priority')
    s.loc[idx,'curve_uses_11ext']=len(chosen)>0 and chosen.iloc[0].sector=='s1_s1_ext'
s.to_csv(OUT/'gate090_nonzero_residual_exact.csv',index=False)
result['gate090']={'rows_residual_gt_1e_12':len(s),'publishable':int(s.publishable.sum()),'bound_over_1pct':int((s.publishable & s.unzeroed_relative_bound.gt(.01)).sum()),'used_by_curve':int(s.curve_uses_11ext.sum()),'worst_row':s.loc[s.unzeroed_relative_bound.idxmax(),['N','sector','insertion','rank','X_label','Z_phys_id','me','target_span_residual','unzeroed_relative_bound','unzeroed_bound_lambda','publishable','curve_uses_11ext']].to_dict()}
print(json.dumps(result,indent=2,default=lambda x:x.item()))
(OUT/'repro_results.json').write_text(json.dumps(result,indent=2,default=lambda x:x.item()),encoding='utf-8')
