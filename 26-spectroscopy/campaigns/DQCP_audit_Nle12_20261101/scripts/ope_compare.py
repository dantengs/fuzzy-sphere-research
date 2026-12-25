# 核心 OPE 比对：旧版本 vs 同 (N,g) 的 Tcc ope.toml；再比 ope3_named 的所有本地版本。
import glob, os, re, sys, tomllib, json
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = A + '/data/'
G = {5: 0.8642902899515241, 6: 0.8614354464649371, 7: 0.8715829719358338, 8: 0.8903705662882018, 9: 0.9149510000000001, 10: 0.9437, 11: 0.9753477137817606, 12: 1.0092383457693275}
REF = {}
for N in range(5, 13):
    run = 'supp_v027_20261016' if N <= 10 else 'supp_v0116_20261012'
    REF[(N, G[N])] = tomllib.load(open(f'{D}N{N:02d}/authoritative/cluster/Tcc_v0.0.1_20261011/results/{run}/N{N}/ope/ope.toml', 'rb'))
for d in glob.glob(A + '/compare/local_tcc_legacy_g/N*_g*'):
    m = re.search(r'N(\d+)_g([\d.]+)$', d); p = d + '/run/ope/ope.toml'
    if m and os.path.exists(p): REF[(int(m.group(1)), float(m.group(2)))] = tomllib.load(open(p, 'rb'))
MAP = {'f_phi_phi_s_raw': 'raw:phi_phi_S', 'f_phi_phi_t_raw': 'raw:phi_phi_T14', 'f_phi_phi_stress_raw': 'raw:phi_phi_stress', 'f_phi_phi_j_raw': 'f_phi_phi_J',
       'f_phi_phi_s_projected': 'projected_all:phi_phi_S', 'f_phi_phi_t_projected': 'projected_all:phi_phi_T14', 'f_phi_phi_stress_projected': 'projected_all:phi_phi_stress', 'f_phi_phi_j_projected': 'f_phi_phi_J',
       'phi_phi_S': 'raw:phi_phi_S', 'phi_phi_T14': 'raw:phi_phi_T14', 'phi_phi_stress': 'raw:phi_phi_stress', 'phi_phi_J': 'f_phi_phi_J'}
o = pd.read_csv(A + '/compare/ope_anchor_long.csv', low_memory=False)
o = o[o.family != 'tcc'].copy()
o['g'] = pd.to_numeric(o.g, errors='coerce')
rows = []
for r in o.itertuples():
    k = MAP.get(r.channel)
    if not k: continue
    N = int(r.N)
    g = r.g if np.isfinite(r.g) else None
    cand = [(kk, v) for kk, v in REF.items() if kk[0] == N and (g is None or abs(kk[1] - g) < 2e-5)]
    if g is None and (N, G.get(N)) in REF: cand = [((N, G[N]), REF[(N, G[N])])]
    if not cand:
        rows.append(dict(N=N, g=g, family=r.family, version=r.version, channel=r.channel, value=r.value, status='no_same_g_ref', source=r.source)); continue
    kk, v = cand[0]
    x = v.get(k)
    if x is None: continue
    rows.append(dict(N=N, g=kk[1], family=r.family, version=r.version, channel=r.channel, value=r.value, tcc=x, diff=r.value - x, source=r.source, status='cmp'))
R = pd.DataFrame(rows)
R.to_csv(A + '/compare/ope_vs_tcc_same_g.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 180, 'display.max_rows', 200)
c = R[R.status == 'cmp']
print(c.groupby(['family', 'version', 'N', 'g']).agg(n=('diff', 'size'), maxabs=('diff', lambda s: float(s.abs().max()))).reset_index().to_string())
print(R[R.status != 'cmp'].groupby(['family', 'version', 'N', 'g'], dropna=False).size().to_string())
print('max abs diff overall', c['diff'].abs().max(), ' n>1e-6', int((c['diff'].abs() > 1e-6).sum()))
print(c[c['diff'].abs() > 1e-6].sort_values('diff', key=np.abs, ascending=False).head(16)[['N', 'g', 'family', 'version', 'channel', 'value', 'tcc', 'diff']].to_string())
# ope3_named 所有本地版本
man = pd.read_csv(A + '/catalog/file_manifest.csv', encoding='utf-8-sig', dtype=str, on_bad_lines='skip')
man['name'] = man.copy_path.str.rsplit('__', n=1).str[-1]
rows = []
for _, m in man[man.name == 'ope3_named.csv'].iterrows():
    try: x = pd.read_csv(D + m.copy_path, comment='#')
    except Exception: continue
    if not str(m.N).isdigit() or not (5 <= int(m.N) <= 12): continue
    N = int(m.N)
    t = pd.read_csv(f'{D}N{N:02d}/unified/ope_named.csv')
    y = x.merge(t, on=['channel', 'basis'], suffixes=('', '_t'))
    if not len(y): continue
    d = (pd.to_numeric(y.value, errors='coerce') - pd.to_numeric(y.value_t, errors='coerce')).abs()
    rows.append(dict(N=N, family=m.family, version=m.version, sha8=m.sha256[:8], n=len(y), max_diff=float(d.max()), worst=y.channel[d.idxmax()] if d.notna().any() else '', orig=str(m.original_paths)[:110]))
Q = pd.DataFrame(rows); Q.to_csv(A + '/compare/ope3_named_versions_vs_auth.csv', index=False, encoding='utf-8-sig')
print(Q.groupby(['N', 'family', 'version']).agg(n=('n', 'size'), maxd=('max_diff', 'max'), worst=('worst', 'first')).to_string())
