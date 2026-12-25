import pandas as pd, numpy as np
p=r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090'
d=pd.read_csv(p+r'\ope_rows_stageB_exact.csv')
print(d.groupby(['namespace','contraction_status'],dropna=False).size().to_string())
print('missing supported bounds',d[d.cg_status.eq('supported')][['truncation_bound_me','truncation_bound_lambda','truncation_rel_bound']].isna().sum().to_dict())
s=d[d.contraction_status.eq('exact_in_saved_span') & d.target_span_residual.gt(1e-15)]
print('finite residual exact rows',len(s),'publishable',s.publishable.sum())
print(s[['N','sector','insertion','rank','X_label','Z_phys_id','target_span_residual','truncation_out_image_norm','me','publishable']].to_string(index=False))
print('nonfinite inputs in imgn')
i=pd.read_csv(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\stageB_imagenorm_20261022\imgnorm_v2.csv')
print(i.isna().sum().to_dict())
