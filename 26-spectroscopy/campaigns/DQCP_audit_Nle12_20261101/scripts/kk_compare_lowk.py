# k-projection/zw 的 k2_modes 是全部模式表：只取 K²≤0.25 的低 K² 模式，与同 g 的 Tcc 低 K² 模式按能量配对。
import glob, os, re
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = A + '/data/'
man = pd.read_csv(A + '/catalog/file_manifest.csv', encoding='utf-8-sig', dtype=str, on_bad_lines='skip')
man['name'] = man.copy_path.str.rsplit('__', n=1).str[-1]
REF = {}
for d in glob.glob(A + '/compare/local_tcc_legacy_g/N*_g*'):
    m = re.search(r'N(\d+)_g([\d.]+)$', d); p = d + '/run/kk/projected_states.csv'
    if m and os.path.exists(p):
        x = pd.read_csv(p); REF[(int(m.group(1)), float(m.group(2)))] = x[np.isclose(x.threshold, 0.25)]
G = {10: 0.9437}
REF[(10, 0.9437)] = (lambda x: x[np.isclose(x.threshold, 0.25)])(pd.read_csv(f'{D}N10/unified/kk_modes.csv'))
rows = []
for _, m in man[man.name.isin(['k2_modes.csv', 'n10_k2_modes.csv'])].iterrows():
    if m.family not in ('zw', 'kproj_atlas', 'cluster_only', 'beta_vs_zw'): continue
    t = pd.read_csv(D + m.copy_path, encoding='utf-8-sig', low_memory=False)
    if not {'spin', 'c2', 'k2', 'energy'} <= set(t.columns): continue
    N = int(t.nm.iloc[0]) if 'nm' in t else int(m.N)
    if N == 9: continue
    low = t[t.k2 <= 0.25]
    best = None
    for k, r in REF.items():
        if k[0] != N: continue
        d = []; dk = []; un = 0
        for x in low.itertuples():
            y = r[(r.L == x.spin) & (r.C2.round() == round(x.c2))]
            if not len(y): un += 1; continue
            i = (y.energy - x.energy).abs().idxmin()
            de = abs(y.energy[i] - x.energy)
            if de > 2e-3: un += 1; continue
            d.append(de); dk.append(abs(y.K2[i] - x.k2))
        if d and (best is None or np.median(d) < best['med_dE']):
            best = dict(ref_g=k[1], n_low=len(low), matched=len(d), unmatched=un, med_dE=float(np.median(d)), max_dE=float(np.max(d)), max_dK2=float(np.max(dk)), med_dK2=float(np.median(dk)))
    if best:
        rows.append(dict(family=m.family, version=m.version, N=N, name=m['name'], sha8=m.sha256[:8], **best))
o = pd.DataFrame(rows); o.to_csv(A + '/compare/kk_lowK_vs_tcc.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 180)
print(o.to_string(float_format=lambda x: f'{x:.2e}'))
