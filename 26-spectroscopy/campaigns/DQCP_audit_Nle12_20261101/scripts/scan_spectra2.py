# 谱比对第二版：只比原始本征能级（剔除 KK 投影模式表），只比 Tcc 窗口保证完整的 Δ≤5.9。
import csv, os, re, sys, collections, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from speclib import *
cat = A + '/catalog/'; D = A + '/data/'
man = list(csv.DictReader(open(cat + 'file_manifest.csv', encoding='utf-8-sig')))
REF = {N: load_reference(N) for N in range(5, 13)}
EX = {}
for N, R in REF.items():
    E0 = float(R[(R.C2i == 0) & (R.L == 0)].energy.min())
    EJ = float(R[(R.C2i == 3) & (R.L == 1)].energy.min())
    a = 2 / (EJ - E0)
    win = {(int(L), int(c)): np.sort(g.energy.values) for (L, c), g in R.groupby(['L', 'C2i'])}
    EX[N] = dict(E0=E0, EJ=EJ, alpha=a, win=win, Ecut=E0 + 5.9 / a)
MODE = {'mode', 'K2', 'sigmaE', 'threshold', 'energy_mixing_residual', 'Hmixres', 'projected_mode', 'projected_index', 'K2_expectation', 'lambda_canonical', 'ratio', 'signed_amplitude_arbitrary_phase', 'signed_amplitude_stored_gauge', 'Delta_mixing_residual', 'cost', 'overlap', 'dominant_weight'}
def cmp(N, df):
    e = EX[N]; sub = df[df.E <= e['Ecut']]
    d = []; miss = 0; nokey = 0; offenders = []
    for L, c, E in zip(sub.L, sub.C2, sub.E):
        k = (int(L), int(c))
        if k not in e['win']:
            nokey += 1; continue
        arr = e['win'][k]; i = np.searchsorted(arr, E)
        dd = float(np.min(np.abs(arr[max(i - 1, 0):i + 1] - E)))
        d.append(dd)
        if dd > 1e-6: offenders.append((int(L), int(c), round(E, 6), round(dd, 8)))
    d = np.array(d) if d else np.array([])
    offenders.sort(key=lambda x: -x[3])
    return dict(n_cmp=len(d), n_nokey=nokey, max_dE=float(d.max()) if len(d) else np.nan, med_dE=float(np.median(d)) if len(d) else np.nan,
                n_gt_1e8=int((d > 1e-8).sum()), n_gt_1e6=int((d > 1e-6).sum()), n_gt_1e4=int((d > 1e-4).sum()), offenders=json.dumps(offenders[:6]))
rows = []
for m in man:
    rel = m['copy_path']; name = rel.rsplit('__', 1)[-1]; p = D + rel
    if not name.lower().endswith(('.csv', '.tsv')) or int(m['size']) > 200e6: continue
    try:
        head = read_table(p, nrows=2)
    except Exception:
        continue
    cols = set(head.columns)
    if pick(list(cols), *ECOL) is None or (cols & MODE): continue
    try:
        can = to_canonical(read_table(p), p)
    except Exception:
        continue
    if can is None: continue
    Ncol = sorted(set(int(x) for x in can.N.dropna().unique())) if can.N.notna().any() else []
    Ns = Ncol or ([int(m['N'])] if m['N'].isdigit() else [])
    for N in Ns:
        sub = can if not Ncol else can[can.N == N]
        r = dict(sha8=m['sha256'][:8], family=m['family'], version=m['version'], name=name, N=N, rows=len(sub), n_orig=m['n_original_paths'], copy_path=rel)
        r['g_col'] = float(sub.g.dropna().iloc[0]) if sub.g.notna().any() else np.nan
        vac = sub[(sub.L == 0) & (sub.C2 == 0)]
        r['E_vac'] = float(vac.E.min()) if len(vac) else np.nan
        r['max_H_res'] = float(sub.H_res.max()) if sub.H_res.notna().any() else np.nan
        r['max_C2_res'] = float(sub.C2_res.max()) if sub.C2_res.notna().any() else np.nan
        if N in EX:
            r['dE0'] = r['E_vac'] - EX[N]['E0'] if len(vac) else np.nan
            r.update(cmp(N, sub))
        rows.append(r)
o = pd.DataFrame(rows)
o.to_csv(A + '/compare/spectrum_sources_vs_tcc_v2.csv', index=False, encoding='utf-8-sig')
def verdict(r):
    if not (5 <= r.N <= 12): return 'N_no_ref'
    if r.n_cmp == 0: return 'no_overlap'
    if r.get('max_dE', 0) <= 1e-8: return 'agree_1e-8'
    if r.max_dE <= 1e-6: return 'agree_1e-6'
    if np.isfinite(r.dE0) and abs(r.dE0) > 1e-7: return 'different_g(E0差)'
    if r.med_dE > 1e-5: return 'different_g_or_sector'
    return 'DISAGREE_some_levels'
o['verdict'] = o.apply(verdict, axis=1)
o.to_csv(A + '/compare/spectrum_sources_vs_tcc_v2.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 220, 'display.max_rows', 400, 'display.max_colwidth', 40)
print(o.groupby(['verdict']).size())
print(o.groupby(['family', 'N', 'verdict']).agg(n=('rows', 'size'), maxdE=('max_dE', 'max'), dE0=('dE0', lambda s: float(np.nanmax(np.abs(s))) if s.notna().any() else np.nan)).to_string())
