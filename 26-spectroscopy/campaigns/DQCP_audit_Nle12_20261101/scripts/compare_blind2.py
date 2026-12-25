# 轨迹拟合与 OPE 曲线：新正式运行 vs verify_v7(N12 影子) vs v0.3.5 vs N12_latest。不做解盲。
import os, json
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NEW = A + '/blind/results/gate090/run/'
V7 = r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.5.0_20261025\results\verify_formal_blind_v7\run/'
V35 = r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090/'
tn = pd.read_csv(NEW + 'primary_tracks.csv'); t7 = pd.read_csv(V7 + 'primary_tracks.csv'); t5 = pd.read_csv(V35 + 'primary_tracks.csv')
cols = ['blind_name', 'nN', 'fit_intercept', 'fit_err_main', 'fit_slope']
m = tn[cols + [f'Delta_N{n}' for n in range(5, 13)]].merge(t7[cols + ['Delta_N12']], on='blind_name', how='outer', suffixes=('', '_v7'), indicator=True).merge(t5[['blind_name', 'fit_intercept', 'Delta_N12']].rename(columns={'fit_intercept': 'fit_intercept_v35', 'Delta_N12': 'Delta_N12_v35'}), on='blind_name', how='left')
m['d_int_v7'] = m.fit_intercept - m.fit_intercept_v7; m['d_N12_v7'] = m.Delta_N12 - m.Delta_N12_v7
m.to_csv(A + '/blind/compare_tracks.csv', index=False, encoding='utf-8-sig')
print('tracks', len(m), m._merge.value_counts().to_dict(), 'max |dInt| v7', m.d_int_v7.abs().max(), 'max |dN12| v7', m.d_N12_v7.abs().max())
core = m[m.blind_name.str.match(r'^(5\|L0\|P-1\|b1|14\|L0\|P\+1\|b1|1\|L0\|P\+1\|b[12]|10\|L1\|P\+1\|b1|1\|L2\|P\+1\|b1)$')]
pd.set_option('display.width', 200)
print(core[['blind_name', 'nN', 'fit_intercept', 'fit_err_main', 'fit_intercept_v7', 'fit_intercept_v35', 'Delta_N10', 'Delta_N11', 'Delta_N12']].to_string(float_format=lambda x: f'{x:.6f}'))
cn = pd.read_csv(NEW + 'ope_curves.csv'); c7 = pd.read_csv(V7 + 'ope_curves.csv')
print(cn.columns.tolist()[:40])
k = [c for c in ('route', 'rank', 'X_track', 'Z_track') if c in cn.columns]
val = [c for c in cn.columns if c in ('iso_intercept', 'lambda_N12', 'iso_N12', 'iso_err_main')]
M = cn.merge(c7, on=k, how='outer', suffixes=('', '_v7'), indicator=True)
print('curves', M._merge.value_counts().to_dict())
for c in val:
    if c + '_v7' in M: print(c, 'max abs diff', float((M[c] - M[c + '_v7']).abs().max()), 'n diff>1e-8', int(((M[c] - M[c + '_v7']).abs() > 1e-8).sum()))
M.to_csv(A + '/blind/compare_ope_curves.csv', index=False, encoding='utf-8-sig')
