# 扫描所有带能量+L+C2 的表，判断其 N、g（真空能匹配），并与 Tcc 标杆比较。
import csv, os, re, sys, collections
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from speclib import *
cat = A + '/catalog/'; D = A + '/data/'
man = list(csv.DictReader(open(cat + 'file_manifest.csv', encoding='utf-8-sig')))
REF = {N: load_reference(N) for N in range(5, 13)}
E0 = {N: float(REF[N][(REF[N].C2i == 0) & (REF[N].L == 0)].energy.min()) for N in REF}
# 各 N 的 E0(g) 插值：Fig.3 宽网格（Tcc）
fig = pd.read_csv(r'E:\CodeXFiles\fuzzy sphere计算事务\fig3_m2_submit_20261023\results_all_merged.csv')
fig = fig[fig.status == 'ok'].sort_values(['N', 'g'])
def infer_g(N, e):
    if N not in REF: return np.nan
    f = fig[fig.N == N]
    return float(np.interp(e, f.E0.values, f.g.values)) if f.E0.is_monotonic_increasing else float(np.interp(-e, -f.E0.values, f.g.values))
def ref_compare(N, df, tol=1e-6):
    """按 (L,C2) 对最近 Tcc 能级，返回 匹配统计。"""
    R = REF[N]; out = []
    win = {}
    for (L, c), g in R.groupby(['L', 'C2i']): win[(int(L), int(c))] = np.sort(g.energy.values)
    d = []; unmatched = 0; outside = 0; nokey = 0
    for L, c, e in zip(df.L, df.C2, df.E):
        k = (int(L), int(c))
        if k not in win: nokey += 1; continue
        arr = win[k]
        i = np.searchsorted(arr, e); cand = arr[max(i - 1, 0):i + 1]
        dd = float(np.min(np.abs(cand - e)))
        if e > arr[-1] + 1e-3: outside += 1; continue
        d.append(dd)
    d = np.array(d) if d else np.array([np.nan])
    return dict(n_cmp=int(np.isfinite(d).sum()), max_dE=float(np.nanmax(d)), median_dE=float(np.nanmedian(d)), n_gt_1e6=int(np.nansum(d > 1e-6)), n_gt_1e3=int(np.nansum(d > 1e-3)), outside=outside, nokey=nokey)
rows = []; skipped = collections.Counter()
for m in man:
    rel = m['copy_path']; name = rel.rsplit('__', 1)[-1]; p = D + rel
    if not name.lower().endswith(('.csv', '.tsv')): continue
    if int(m['size']) > 200e6: skipped['big'] += 1; continue
    try:
        head = read_table(p, nrows=2)
    except Exception:
        skipped['readerr'] += 1; continue
    if pick(list(head.columns), *ECOL) is None: continue
    try:
        df = read_table(p)
        can = to_canonical(df, p)
    except Exception as e:
        skipped['parseerr'] += 1; continue
    if can is None: continue
    # N 候选
    Ncol = sorted(set(int(x) for x in can.N.dropna().unique())) if can.N.notna().any() else []
    Ns = Ncol or ([int(m['N'])] if m['N'].isdigit() else [])
    for N in (Ns or [None]):
        sub = can if not Ncol else can[can.N == N]
        rec = dict(sha8=m['sha256'][:8], family=m['family'], version=m['version'], quantity=m['quantity'], name=name, copy_path=rel, n_orig=m['n_original_paths'], N=N, rows=len(sub))
        rec['g_col'] = float(sub.g.dropna().iloc[0]) if sub.g.notna().any() else np.nan
        vac = sub[(sub.L == 0) & (sub.C2 == 0)]
        rec['E_vac'] = float(vac.E.min()) if len(vac) else np.nan
        rec['max_H_res'] = float(sub.H_res.max()) if sub.H_res.notna().any() else np.nan
        rec['max_C2_res'] = float(sub.C2_res.max()) if sub.C2_res.notna().any() else np.nan
        if N in REF:
            rec['dE0_vs_prod'] = rec['E_vac'] - E0[N] if len(vac) else np.nan
            rec['g_inferred'] = infer_g(N, rec['E_vac']) if len(vac) else np.nan
            rec.update(ref_compare(N, sub))
        rows.append(rec)
out = pd.DataFrame(rows)
out.to_csv(A + '/compare/spectrum_sources_vs_tcc.csv', index=False, encoding='utf-8-sig')
print('tables', len(out), skipped)
print(out.groupby(['family', 'N'], dropna=False).agg(n=('rows', 'size'), rows=('rows', 'sum'), maxdE=('max_dE', 'max')).to_string())
