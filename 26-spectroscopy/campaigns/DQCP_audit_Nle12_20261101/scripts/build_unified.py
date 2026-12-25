# 由权威 Tcc 文本数据生成每个 N 的统一格式表（data/N{NN}/unified/*.csv），字段说明见 data/SCHEMA.md。
import glob, json, os, re, sys, tomllib
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = 'Tcc_v0.0.1_20261011/results/'
def dirs(N):
    if N <= 10:
        d = f'N{N}' if N < 10 else 'N10_L4'
        return dict(run=f'{T}supp_v027_20261016/N{N}', ope3=f'{T}ope3_20261016/{d}', parity=f'{T}parity_20261016/{d}', fullq=f'Tcc_XY_Missing_20261017/fullQ/N{N}', half=f'Tcc_XY_Missing_20261017/stageB/half/N{N}')
    if N == 11:
        return dict(run=f'{T}supp_v0116_20261012/N11', ope3=f'{T}ope3_20261012/N11', parity=f'{T}parity_20261013/N11', fullq='Tcc_XY_Missing_20261017/fullQ/N11', half='Tcc_XY_Missing_20261017/stageB/half/N11')
    return dict(run=f'{T}supp_v0116_20261012/N12', ope3=f'{T}ope3_20261012/N12', parity=f'{T}parity_20261013/N12', fullq=f'{T}fullQ_mainchain_20261028/N12', half='')
summary = []
for N in range(5, 13):
    B = f'{A}/data/N{N:02d}/authoritative/cluster/'
    U = f'{A}/data/N{N:02d}/unified/'; os.makedirs(U, exist_ok=True)
    D = dirs(N)
    rep = tomllib.load(open(B + D['run'] + '/physics_report.toml', 'rb'))
    cov = tomllib.load(open(B + D['run'] + '/coverage_run.toml', 'rb'))
    g = cov['run']['g']; alpha = rep['alpha']
    o3 = tomllib.load(open(B + D['ope3'] + '/ope3.toml', 'rb'))
    def _deep(t, k):
        if k in t: return t[k]
        for v in t.values():
            if isinstance(v, dict):
                r = _deep(v, k)
                if r is not None: return r
        return None
    o3 = {k: _deep(o3, k) for k in ('phi_normalization', 'Z_T', 'Z_S_raw', 'beta', 'vacuum_expectation_Os', 'code_tree')}
    meta = json.load(open(f'{A}/data/N{N:02d}/blind_inputs/kk/meta.json', encoding='utf-8'))
    cal = meta['calibration']
    E0 = cal.get('E0', None)
    rowcal = dict(N=N, g=g, alpha=alpha, E0=E0, E_current=rep.get('E_current'), F=rep.get('F'), c1=cal['coefficients'][0], c2=cal['coefficients'][1],
                  Z_phi=o3.get('phi_normalization'), Z_T=o3.get('Z_T'), Z_S_raw=o3.get('Z_S_raw'), beta=json.dumps(o3.get('beta')), vev_Os=o3.get('vacuum_expectation_Os'),
                  tcc_version=rep.get('tcc_version'), code_tree=o3.get('code_tree'), run_dir=D['run'], ope3_dir=D['ope3'], parity_dir=D['parity'], fullq_dir=D['fullq'])
    pd.DataFrame([rowcal]).to_csv(U + 'calibration.csv', index=False)
    # 谱 + 宇称
    sp = pd.read_csv(B + D['run'] + '/spectrum.tsv', sep='\t')
    par = pd.read_csv(B + D['parity'] + '/parity.csv')
    pb = par[par.window == 'block'].copy()
    sp['block'] = 's' + sp.sA.astype(str) + '_s' + sp.sB.astype(str) + '_L' + sp.L.astype(str)
    sp['N'] = N; sp['g'] = g
    sp['Delta'] = alpha * (sp.energy - E0)
    sp['C2i'] = sp.C2.round().astype(int)
    pb2 = pb[['sA', 'sB', 'L', 'X', 'index', 'energy', 'P', 'P_raw', 'residual']].rename(columns={'energy': 'E_par', 'residual': 'P_res'})
    # 按 (块,X,能量) 对齐：同一块内能量排序一致
    sp['E_key'] = sp.energy.round(8); pb2['E_key'] = pb2.E_par.round(8)
    m = sp.merge(pb2.drop(columns=['index']).drop_duplicates(['sA', 'sB', 'L', 'X', 'E_key']), on=['sA', 'sB', 'L', 'X', 'E_key'], how='left')
    m['in_parity_window'] = m.P.notna()
    m = m.drop(columns=['E_key', 'E_par'])
    cols = ['N', 'g', 'block', 'sA', 'sB', 'L', 'X', 'energy', 'Delta', 'C2', 'C2i', 'P', 'P_raw', 'P_res', 'C2_res', 'H_res', 'converged', 'sector_dim', 'in_parity_window']
    m[cols].to_csv(U + 'spectrum_all_copies.csv', index=False, float_format='%.15g')
    # 去重：同一 (L,C2,P) 且 |ΔE|≤1e-7 视为同一物理能级（多重态副本）
    rows = []
    for (L, c, P), gg in m.groupby(['L', 'C2i', 'P'], dropna=False):
        gg = gg.sort_values('energy'); cur = []
        for r in gg.itertuples():
            if cur and r.energy - cur[-1].energy > 1e-7:
                rows.append(cur); cur = []
            cur.append(r)
        if cur: rows.append(cur)
    lev = []
    for cl in rows:
        best = min(cl, key=lambda r: r.H_res if np.isfinite(r.H_res) else 1)
        lev.append(dict(N=N, g=g, L=best.L, C2=best.C2i, P=best.P, energy=best.energy, Delta=best.Delta, n_copies=len(cl), blocks=','.join(sorted(set(r.block for r in cl))), max_copy_dE=max(r.energy for r in cl) - min(r.energy for r in cl), H_res=best.H_res, C2_res=best.C2_res))
    lev = pd.DataFrame(lev).sort_values(['Delta', 'L', 'C2'])
    lev.to_csv(U + 'levels_dedup.csv', index=False, float_format='%.15g')
    par.assign(N=N, g=g).to_csv(U + 'parity_all_windows.csv', index=False, float_format='%.15g')
    # KK
    n_modes = 0
    for name, out in (('kk/projected_states.csv', 'kk_modes.csv'), ('kk/channel_coverage.csv', 'kk_channels.csv')):
        p = B + D['run'] + '/' + name
        if os.path.exists(p):
            x = pd.read_csv(p); x.insert(0, 'N', N); x.to_csv(U + out, index=False, float_format='%.15g')
            if out == 'kk_modes.csv': n_modes = len(x)
    pk = B + D['parity'] + '/parity_kk.csv'
    if os.path.exists(pk): pd.read_csv(pk).assign(N=N).to_csv(U + 'kk_modes_parity.csv', index=False, float_format='%.15g')
    # OPE
    for fn, out in (('ope3_named.csv', 'ope_named.csv'), ('ope3_three_point.csv', 'ope_three_point.csv'), ('ope3_spin2_singlet_insertion.csv', 'ope_spin2_singlet.csv')):
        p = B + D['ope3'] + '/' + fn
        if os.path.exists(p): pd.read_csv(p).assign(N=N).to_csv(U + out, index=False, float_format='%.15g')
    p = B + D['parity'] + '/ope3_phiphi_spin_parity.csv'
    if os.path.exists(p): pd.read_csv(p).assign(N=N).to_csv(U + 'ope_phiphi_spin.csv', index=False, float_format='%.15g')
    fq = B + D['fullq'] + '/xy_blocks_raw.csv'
    n_fq = 0
    if os.path.exists(fq):
        x = pd.read_csv(fq).assign(N=N, sector_kind='integer_fullQ'); n_fq = len(x); x.to_csv(U + 'ope_fullq_raw.csv', index=False, float_format='%.15g')
    if D['half'] and os.path.exists(B + D['half'] + '/xy_blocks_raw.csv'):
        pd.read_csv(B + D['half'] + '/xy_blocks_raw.csv').assign(N=N, sector_kind='half_stageB').to_csv(U + 'ope_half_raw.csv', index=False, float_format='%.15g')
    summary.append(dict(N=N, g=g, alpha=alpha, copies=len(m), levels=len(lev), Delta_top=float(lev.Delta.max()), kk_modes=n_modes, fullq_rows=n_fq, P_missing=int(m.P.isna().sum())))
# 耦合扫描（Tcc 系列）
fig = pd.read_csv(r'E:\CodeXFiles\fuzzy sphere计算事务\fig3_m2_submit_20261023\results_all_merged.csv')
st = pd.read_csv(r'E:\CodeXFiles\fuzzy sphere计算事务\stfig5_results_20261026\stfig5_long.csv')
tv = sorted(glob.glob(r'E:\CodeXFiles\fuzzy sphere计算事务\stfig5_results_20261026\TableV\*.csv'))
for N in range(5, 13):
    U = f'{A}/data/N{N:02d}/unified/'
    fig[fig.N == N][['N', 'g', 'is_gstar', 'E0', 'E_phi', 'gap_phi', 'A_phi', 'm2_component', 'm2_SO5sum', 'ground_C2', 'phi_C2', 'ground_H_res', 'phi_H_res', 'phi_P_phys', 'runner', 'status', 'source_csv']].to_csv(U + 'gscan_fig3.csv', index=False, float_format='%.15g')
    st[st.N == N].to_csv(U + 'gscan_stfig5.csv', index=False, float_format='%.15g')
s = pd.DataFrame(summary)
s.to_csv(A + '/catalog/unified_summary.csv', index=False)
print(s.to_string())
