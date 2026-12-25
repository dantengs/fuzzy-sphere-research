# KK 投影模式比对：旧表 vs 同 (N,g) 的 Tcc（权威或本机同 g 重算）。按 (L,C2) 内能量最近配对，比较 K² 与 0.25 判定。
import glob, json, os, re, sys
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = A + '/data/'
man = pd.read_csv(A + '/catalog/file_manifest.csv', encoding='utf-8-sig', dtype=str, on_bad_lines='skip')
man['name'] = man.copy_path.str.rsplit('__', n=1).str[-1]
REF = {}
def addref(N, g, p, src):
    x = pd.read_csv(p); x = x[np.isclose(x.threshold, 0.25)] if 'threshold' in x else x
    x = x.rename(columns={'K2_expectation': 'K2'})
    REF[(N, g)] = dict(x=x, src=src, g=g)
G = {5: 0.8642902899515241, 6: 0.8614354464649371, 7: 0.8715829719358338, 8: 0.8903705662882018, 9: 0.9149510000000001, 10: 0.9437, 11: 0.9753477137817606, 12: 1.0092383457693275}
for N in range(5, 13):
    addref(N, G[N], f'{D}N{N:02d}/unified/kk_modes.csv', 'tcc_production')
for d in glob.glob(A + '/compare/local_tcc_legacy_g/N*_g*'):
    m = re.search(r'N(\d+)_g([\d.]+)$', d); p = d + '/run/kk/projected_states.csv'
    if m and os.path.exists(p): addref(int(m.group(1)), float(m.group(2)), p, 'tcc_local_same_g')
rows = []
def cmp(tab, ref):
    d = []; dk = []; flip = 0; n = 0; offe = []
    for (L, c), g in tab.groupby(['L', 'C2']):
        r = ref[(ref.L == L) & (ref.C2.round() == round(c))]
        if not len(r): continue
        for e, k in zip(g.E, g.K2):
            i = (r.energy - e).abs().idxmin(); de = abs(r.energy[i] - e); n += 1
            d.append(de)
            if de < 2e-6:
                dk.append(abs(r.K2[i] - k))
                flip += int((r.K2[i] <= 0.25) != (k <= 0.25))
    return dict(n=n, max_dE=float(np.max(d)) if d else np.nan, med_dE=float(np.median(d)) if d else np.nan, n_E_match=len(dk), max_dK2=float(np.max(dk)) if dk else np.nan, med_dK2=float(np.median(dk)) if dk else np.nan, flips_0p25=flip)
pat = re.compile(r'(?i)^(.*projected_states\.csv|k2_modes\.csv|n10_k2_modes\.csv|signed_k2_modes\.csv|k2_spectrum\.csv|projected_modes\.csv|KK_projected_states\.csv)$')
for _, m in man[man.name.str.match(pat)].iterrows():
    if m.family in ('test_fixture',) or re.search(r'negative_tests|blind_full_test', str(m.original_paths)): continue
    try: x = pd.read_csv(D + m.copy_path, encoding='utf-8-sig', low_memory=False)
    except Exception: continue
    cols = x.columns
    Lc = next((c for c in ('L', 'spin', 'ell') if c in cols), None); Cc = next((c for c in ('C2', 'c2') if c in cols), None)
    Ec = next((c for c in ('energy', 'E') if c in cols), None); Kc = next((c for c in ('K2', 'k2', 'K2_expectation') if c in cols), None)
    if not all([Lc, Cc, Ec, Kc]): continue
    if 'threshold' in cols: x = x[np.isclose(pd.to_numeric(x.threshold, errors='coerce'), 0.25)]
    t = pd.DataFrame({'L': pd.to_numeric(x[Lc], errors='coerce'), 'C2': pd.to_numeric(x[Cc], errors='coerce'), 'E': pd.to_numeric(x[Ec], errors='coerce'), 'K2': pd.to_numeric(x[Kc], errors='coerce')}).dropna()
    if not len(t): continue
    Ns = sorted(set(pd.to_numeric(x['nm'], errors='coerce').dropna().astype(int))) if 'nm' in cols else sorted(set(pd.to_numeric(x['N'], errors='coerce').dropna().astype(int))) if 'N' in cols else ([int(m.N)] if str(m.N).isdigit() else [])
    for N in Ns:
        tt = t if len(Ns) == 1 else t.loc[(pd.to_numeric(x['nm'] if 'nm' in cols else x['N'], errors='coerce') == N).reindex(t.index, fill_value=False)]
        cand = [(k, v) for k, v in REF.items() if k[0] == N]
        best = None
        for k, v in cand:
            res = cmp(tt, v['x'])
            if res['n'] and (best is None or res['med_dE'] < best[1]['med_dE']): best = (k, res, v['src'])
        if not best: continue
        r = dict(family=m.family, version=m.version, name=m['name'], N=N, modes=len(tt), ref_g=best[0][1], ref=best[2], sha8=m.sha256[:8], copy_path=m.copy_path)
        r.update(best[1]); rows.append(r)
o = pd.DataFrame(rows)
def v(r):
    if r.med_dE > 1e-5: return 'no_same_g_ref_or_other_sector'
    if r.n_E_match == 0: return 'no_E_match'
    if r.flips_0p25 == 0 and r.max_dK2 < 1e-6: return 'agree'
    if r.flips_0p25 == 0: return 'K2_value_differs_no_flip'
    return 'K2_FLIP_at_0.25'
o['verdict'] = o.apply(v, axis=1)
o.to_csv(A + '/compare/kk_sources_vs_tcc.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 200, 'display.max_rows', 300)
print(o.groupby(['family', 'version', 'verdict']).agg(tables=('modes', 'size'), maxdK=('max_dK2', 'max'), flips=('flips_0p25', 'sum'), Ns=('N', lambda s: ','.join(map(str, sorted(set(s)))))).reset_index().to_string())
