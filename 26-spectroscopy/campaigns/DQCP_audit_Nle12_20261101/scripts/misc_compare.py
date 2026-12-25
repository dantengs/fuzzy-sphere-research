# 半整数扇区、DMRG、RBM/exact-L 的专项比较；结果写 compare/misc_compare.json。
import glob, json, os, re, sys
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = A + '/data/'
man = pd.read_csv(A + '/catalog/file_manifest.csv', encoding='utf-8-sig', dtype=str, on_bad_lines='skip')
man['name'] = man.copy_path.str.rsplit('__', n=1).str[-1]
out = {}
# 1 半整数：Tcc ope3 phiphi half 行的能量 vs Zhou half 窗口（同 N、同 g）
def half_ref(N):
    x = pd.read_csv(f'{D}N{N:02d}/unified/ope_phiphi_spin.csv')
    x = x[x.sector.astype(str).str.contains('half')]
    return x
rows = []
for _, m in man[man.name.isin(['half_L0.csv', 'half_L1.csv', 'spectrum.csv']) & man.N.isin(['10', '11', '12'])].iterrows():
    t = pd.read_csv(D + m.copy_path, encoding='utf-8-sig')
    if not {'L', 'energy', 'c2'} <= set(t.columns): continue
    N = int(t.N.iloc[0]) if 'N' in t else int(m.N)
    if N not in (10, 11, 12): continue
    g = float(t.g.iloc[0]) if 'g' in t else np.nan
    hr = half_ref(N)
    ds = []
    for r in t.itertuples():
        y = hr[(hr.spin == r.L) & (hr.C2.round() == round(r.c2))]
        if len(y): ds.append(float((y.energy - r.energy).abs().min()))
    rows.append(dict(N=N, g=g, src=m.copy_path[-70:], n=len(t), n_cmp=len(ds), max_d=max(ds) if ds else None))
out['half'] = rows
for r in rows: print('half', r)
# 2 DMRG
dm = []
for p in glob.glob(r'E:\CodeXFiles\fuzzy sphere计算优化\dqcp_dmrg\v0.1.0\results_cloud\N*\summary.json') + glob.glob(r'E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\dqcp_dmrg_v0.1.0\**\summary.json', recursive=True):
    try: j = json.load(open(p, encoding='utf-8'))
    except Exception: continue
    for r in j.get('rows', []):
        dm.append(dict(path=p[-60:], target=r.get('target'), chi=r.get('bond_dim'), E=r.get('E'), E_ref=r.get('E_ref'), err=r.get('err'), L2=r.get('L2'), C2=r.get('C2'), dw=r.get('dw')))
dm = pd.DataFrame(dm)
print(dm.groupby('path').agg(n=('E', 'size'), maxerr=('err', lambda s: float(np.nanmax(np.abs(pd.to_numeric(s, errors='coerce'))))), maxdw=('dw', 'max')).to_string() if len(dm) else 'no dmrg')
out['dmrg'] = dm.to_dict('records')
# 3 RBM exact-L：N9 基态扫描 vs Tcc N9 g 网格（stfig5 与 fig3）
st = pd.read_csv(r'E:\CodeXFiles\fuzzy sphere计算事务\fig3_m2_submit_20261023\results_all_merged.csv')
f9 = st[(st.N == 9) & (st.status == 'ok')].sort_values('g')
ex = pd.read_csv(r'E:\CodeXFiles\SO5 DQCP fuzzy sphere\optimization\rbm_exact_l_j_scheme_n9_20260913\rbm\results\n9_certified_v3\exact_ground_scan.csv')
ex['g'] = ex.coupling.abs()
print(ex[['g', 'energy']].to_string())
print(f9[(f9.g > 0.88) & (f9.g < 0.97)][['g', 'E0']].to_string())
out['rbm_grid'] = ex[['g', 'energy']].to_dict('records')
json.dump(out, open(A + '/compare/misc_compare.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=0, default=str)
