# 新正式盲分析 vs 当前已有判断。只读 run/harden/resolve 输出，不读解盲文件，不跑 unblind。
import json, os, re, sys
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NEW = A + '/blind/results/gate090'
def parse(df):
    m = df.phys_level_key.str.extract(r'N(\d+):C(-?\d+):L(\d+):P([+-]\d+|nan):([\d.]+)')
    df = df.copy(); df['N'] = m[0].astype(int); df['C2'] = m[1].astype(int); df['L'] = m[2].astype(int); df['P'] = m[3]; df['E'] = m[4].astype(float)
    return df
N_ = parse(pd.read_csv(NEW + '/resolve/S4_levels_final.csv'))
tab = N_.groupby('N').cls_final_phys.value_counts().unstack(fill_value=0)
tab['total'] = tab.sum(axis=1)
tab.to_csv(A + '/blind/class_counts_gate090.csv')
print(tab.T.to_string())
O85 = parse(pd.read_csv(A + '/blind/results/gate085/resolve/S4_levels_final.csv'))
m85 = N_.merge(O85[['phys_level_key', 'cls_final_phys']], on='phys_level_key', suffixes=('', '_085'))
d = m85[m85.cls_final_phys != m85.cls_final_phys_085]
print('gate090 vs gate085: levels', len(m85), 'changed', len(d))
print(d.groupby(['cls_final_phys', 'cls_final_phys_085']).size().to_string())
d.to_csv(A + '/blind/gate090_vs_gate085_changes.csv', index=False, encoding='utf-8-sig')
BASE = {
 'verify_blind_v7_shadowN12': (r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.5.0_20261025\results\verify_formal_blind_v7\resolve\S4_levels_final.csv', 'cls_final_phys'),
 'N12_latest_v050_only_N12': (r'E:\CodeXFiles\fuzzy sphere计算事务\N12_latest_blind_20261028\results\gate090\resolve\S4_levels_final.csv', 'cls_final_phys'),
 'gate090_v0.3.5': (r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090\raw_levels_classified.csv', 'cls'),
 'blind_v0.3.4': (r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\blind_v0.3.4_20261023\raw_levels_classified.csv', 'cls'),
}
rows = []
for name, (p, c) in BASE.items():
    if not os.path.exists(p):
        print('NOFILE', name, p); continue
    O = pd.read_csv(p)
    O = O[['phys_level_key', c]].rename(columns={c: 'old_cls'}).drop_duplicates('phys_level_key')
    O = parse(O)
    Ns = sorted(O.N.unique())
    N = N_[N_.N.isin(Ns)]
    M = N[['phys_level_key', 'N', 'L', 'C2', 'P', 'E', 'cls_final_phys']].merge(O[['phys_level_key', 'old_cls']], on='phys_level_key', how='outer', indicator=True)
    # 能量键舍入可能差 1e-7：对未对上的再按 (N,C2,L,P) 与能量最近匹配
    lo = M[M._merge == 'left_only']; ro = O[~O.phys_level_key.isin(N.phys_level_key)]
    fix = 0
    for i, r in lo.iterrows():
        cand = ro[(ro.N == r.N) & (ro.C2 == r.C2) & (ro.L == r.L) & (ro.P == r.P)]
        if len(cand):
            j = (cand.E - r.E).abs().idxmin()
            if abs(cand.E[j] - r.E) < 2e-6:
                M.loc[i, 'old_cls'] = cand.old_cls[j]; M.loc[i, '_merge'] = 'both'; fix += 1
                ro = ro.drop(j)
    both = M[M._merge == 'both']
    def norm(x): return x.replace({'primary_resolved': 'primary'}) if c == 'cls' else x
    same = norm(both.cls_final_phys) == both.old_cls
    M.to_csv(A + f'/blind/compare_levels_vs_{name}.csv', index=False, encoding='utf-8-sig')
    for n, g in both.groupby('N'):
        s = same[g.index]
        rows.append(dict(baseline=name, N=int(n), levels=len(g), same=int(s.sum()), changed=int((~s).sum()),
                         only_new=int(((M._merge == 'left_only') & (M.N == n)).sum()), only_old=int((ro.N == n).sum())))
    print('==', name, 'levels', len(both), 'changed', int((~same).sum()), 'only_new', int((M._merge == 'left_only').sum()), 'only_old', len(ro))
    print(both[~same].groupby(['old_cls', 'cls_final_phys']).size().sort_values(ascending=False).head(16).to_string())
R = pd.DataFrame(rows); R.to_csv(A + '/blind/compare_summary.csv', index=False, encoding='utf-8-sig')
print(R.to_string())
# 轨迹与主拟合
Tn = pd.read_csv(NEW + '/run/primary_tracks.csv')
print(Tn.columns.tolist()[:30])
for name, p in (('gate090_v0.3.5', r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090\primary_tracks.csv'), ('verify_v7', r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.5.0_20261025\results\verify_formal_blind_v7\run\primary_tracks.csv')):
    T0 = pd.read_csv(p)
    if 'blind_name' in T0.columns:
        a = Tn.drop_duplicates('blind_name').set_index('blind_name'); b = T0.drop_duplicates('blind_name').set_index('blind_name')
        common = a.index.intersection(b.index)
        d12 = (a.loc[common, 'Delta_N12'] - b.loc[common, 'Delta_N12']).abs() if 'Delta_N12' in a.columns and 'Delta_N12' in b.columns else None
        fitc = [c for c in a.columns if c in ('fit_main_a', 'a_main', 'intercept_main', 'Delta_inf', 'fit_a')]
        print(name, 'tracks new', len(a), 'old', len(b), 'common', len(common), 'only_new', len(a.index.difference(b.index)), 'only_old', len(b.index.difference(a.index)), 'max|dDelta_N12|', None if d12 is None else float(d12.max()))
        for fc in fitc:
            print(' fit col', fc, 'max diff', float((a.loc[common, fc] - b.loc[common, fc]).abs().max()))
