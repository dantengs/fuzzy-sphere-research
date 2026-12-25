# 只读：φφJ 两条路线（修正比较口径）；N12 ope3 的 L=4 能量是否在 KK 目标窗内；半整数 stageB 与 ope3 半整数能量；导出来源汇总。
import glob, json, os, tomllib
import numpy as np, pandas as pd
A = r'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101'
P = r'E:\CodeXFiles\fuzzy sphere计算事务\pure_blind_plan_20261102\provenance'
I = r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs'
rows = []
for N in range(5, 13):
    run = 'supp_v027_20261016' if N <= 10 else 'supp_v0116_20261012'
    t = tomllib.load(open(f'{A}/data/N{N:02d}/authoritative/cluster/Tcc_v0.0.1_20261011/results/{run}/N{N}/ope/ope.toml', 'rb'))
    ps = pd.read_csv(f'{A}/data/N{N:02d}/unified/ope_phiphi_spin.csv')
    h = ps[ps.sector.astype(str).str.contains('half') & (ps.basis == 'raw')]
    j = h[(h.spin == 1) & (h.C2.round() == 3)].sort_values('energy')
    r = dict(N=N, J_run=t['f_phi_phi_J'], J_ope3=float(j.lambda_canonical.iloc[0]), dJ=float(j.lambda_canonical.iloc[0]) - t['f_phi_phi_J'])
    # stageB half 窗口能量 vs ope3 half 能量
    if N <= 11:
        m = json.load(open(f'{I}/stageB_export_20261021/exportB/half/N{N}/stageB_meta.json', encoding='utf-8'))
        d = []
        for sp in h.spin.unique():
            w = m['windows'].get(f'L{int(sp)}')
            if not w: continue
            E = np.array(w['energy'])
            for e in h[h.spin == sp].energy.dropna():
                d.append(np.min(np.abs(E - e)))
        r['ope3half_vs_stageB_maxdE'] = max(d) if d else np.nan; r['n_cmp'] = len(d)
        r['stageB_g'] = str(m.get('input_binding.toml', ''))[:0]
    rows.append(r)
J = pd.DataFrame(rows); J.to_csv(P + '/half_routes.csv', index=False, encoding='utf-8-sig')
print(J.drop(columns=['stageB_g'], errors='ignore').to_string(float_format=lambda x: f'{x:.3e}' if abs(x) < 1e-2 else f'{x:.6f}'))
# N12 L=4
m = json.load(open(f'{A}/data/N12/blind_inputs/kk/meta.json', encoding='utf-8'))
ps = pd.read_csv(f'{A}/data/N12/unified/ope_phiphi_spin.csv'); x = ps[(ps.basis == 'raw') & (ps.sector == 'integer') & (ps.spin == 4)]
t4 = np.concatenate([np.array(e['target_E']) for e in m['edges'] if e['lf'] == 4])
d = [float(np.min(np.abs(t4 - e))) for e in x.energy]
print('N12 ope3 L=4 rows', len(x), 'vs KK L4 target window: max dE', max(d), ' n>1e-7', sum(v > 1e-7 for v in d), ' L4 target states', len(t4), 'edges to L4', [e['key'] for e in m['edges'] if e['lf'] == 4])
print('所以 L4 目标窗只部分被 KK 保存' if any(v > 1e-7 for v in d) else 'N12 L4 全在 KK 目标窗内')
