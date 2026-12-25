# 盲分析判断差异的归因表：v0.3.5(gate090) → v7(规则变) → 新运行(N12 主链)。
import os
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B = A + '/blind/'
a = pd.read_csv(B + 'compare_levels_vs_gate090_v0.3.5.csv', low_memory=False)
v = pd.read_csv(B + 'compare_levels_vs_verify_blind_v7_shadowN12.csv', low_memory=False)
m = a[['phys_level_key', 'N', 'L', 'C2', 'P', 'E', 'cls_final_phys', 'old_cls']].rename(columns={'old_cls': 'cls_v035'}).merge(v[['phys_level_key', 'old_cls']].rename(columns={'old_cls': 'cls_v7'}), on='phys_level_key', how='left')
def norm(x): return 'primary' if x == 'primary_resolved' else x
m['changed_v035_vs_new'] = [norm(n) != o for n, o in zip(m.cls_final_phys, m.cls_v035)]
def cause(r):
    if not r.changed_v035_vs_new: return ''
    if r.cls_final_phys != r.cls_v7: return 'N12 主链（3889 补 (0,0) L3→L4 与完整家族）'
    return '规则 descendant_span_v1（v0.5.0）'
m['cause'] = m.apply(cause, axis=1)
ch = m[m.changed_v035_vs_new].sort_values(['N', 'E'])
ch.to_csv(B + 'level_changes_attributed.csv', index=False, encoding='utf-8-sig')
print(ch.groupby(['cause', 'N']).size().unstack(fill_value=0).to_string())
print(ch.groupby(['cause', 'cls_v035', 'cls_final_phys']).size().to_string())
# P↔D 直接翻转
pd_ = ch[ch.cls_v035.isin(['primary', 'descendant']) & ch.cls_final_phys.isin(['primary', 'primary_resolved', 'descendant'])]
print('direct P<->D', len(pd_)); print(pd_[['phys_level_key', 'cls_v035', 'cls_final_phys', 'cause']].to_string())
# 0.90 与 0.85 的 P↔D
d = pd.read_csv(B + 'gate090_vs_gate085_changes.csv')
print('0.90→0.85 P↔D 直接翻转', int((d.cls_final_phys.isin(['primary', 'primary_resolved', 'descendant']) & d.cls_final_phys_085.isin(['primary', 'primary_resolved', 'descendant'])).sum()))
for g, f in (('N5', 'blind_v0.3.4'),):
    pass
# 主要轨迹
t = pd.read_csv(B + 'results/gate090/run/primary_tracks.csv')
print(t[t.blind_name.isin(['5|L0|P-1|b1', '14|L0|P+1|b1', '1|L0|P+1|b2', '1|L2|P+1|b1', '10|L1|P+1|b1'])][['blind_name', 'Delta_N5', 'Delta_N8', 'Delta_N10', 'Delta_N11', 'Delta_N12', 'fit_intercept', 'fit_err_main']].to_string(float_format=lambda x: f'{x:.4f}'))
s = pd.read_csv(B + 'results/gate090/resolve/S4_ope_rows_identity.csv', low_memory=False)
print(s.columns.tolist()[:50])
print('publishable_ds', s.publishable_ds.value_counts().to_dict() if 'publishable_ds' in s else None)
print(s.groupby('N').publishable_ds.sum().to_dict() if 'publishable_ds' in s else None)
