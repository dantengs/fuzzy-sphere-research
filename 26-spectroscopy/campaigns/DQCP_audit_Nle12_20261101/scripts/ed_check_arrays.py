# 用独立 ED（N≤6，Lz=0、Cartan 零权重扇区）核对 TOML/JSON 中的旧代码能量数组。
# 注意：ED 只含零权重扇区；旧代码在非零权重扇区的能级（如半整数/带电）查不到，记为 not_in_sector，不算错。
import ast, json, os, re, sys, collections
import numpy as np, pandas as pd, scipy.sparse.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from independent_ed import build_H
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
o = pd.read_csv(A + '/compare/toml_energy_arrays.csv', low_memory=False)
o = o[o.path.str.contains(r'(?i)dqcp|so5|zhou|alpha|beta|kimi|gamma|gemini|legacy|Fock|exact', regex=True)]
o = o[~o.path.str.contains(r'(?i)o5_|o5cc|o5-|/o5/|\\o5\\|ising', regex=True)]
o['N'] = pd.to_numeric(o.N, errors='coerce'); o['gabs'] = pd.to_numeric(o.gabs, errors='coerce').abs()
s = o[o.N.isin([4, 5, 6]) & o.gabs.notna() & (o.gabs > 0.5)]
print('arrays with N≤6 and coupling', len(s), s.groupby(['N', s.gabs.round(6)]).size().to_string())
MAT = {}; REF = {}
for N in (4, 5, 6):
    Hd, Hp, st, modes, idx = build_H(N)
    MAT[N] = ((Hd + Hd.T) / 2, (Hp + Hp.T) / 2)
def ref(N, g):
    k = (N, round(g, 9))
    if k in REF: return REF[k]
    Hd, Hp = MAT[N]; H = (Hd - g * Hp)
    if H.shape[0] < 3000: w = np.linalg.eigvalsh(H.toarray())
    else: w = np.sort(sla.eigsh(H.tocsc(), k=400, which='SA', tol=1e-10, return_eigenvectors=False))
    REF[k] = w; return w
rows = []
for r in s.itertuples():
    arr = [float(x) for x in json.loads(r.E_list)]
    w = ref(int(r.N), float(r.gabs))
    top = w[-1]
    d = [float(np.min(np.abs(w - e))) for e in arr]
    inwin = [x for x, e in zip(d, arr) if e <= top]
    rows.append(dict(path=r.path, key=r.key, N=int(r.N), g=r.gabs, n=len(arr), E_min=min(arr), max_d=max(inwin) if inwin else np.nan, n_bad=sum(x > 1e-6 for x in inwin), status=r.status, sector=r.sector))
R = pd.DataFrame(rows); R.to_csv(A + '/compare/toml_energy_vs_independent_ED.csv', index=False, encoding='utf-8-sig')
print(R.n_bad.gt(0).value_counts().to_string())
def fam(p):
    m = re.search(r'(alpha_v0\.0\.1|alpha_0\.1\.0|alpha_0\.2\.0_forecast_fresh|alpha_0\.2\.0|beta_v0\.3\.\d|gamma_v0\.0\.1|kimi-ds-gemini|kimi-ds|gemini_clean_repo|legacy_code_backup_pre_gemini|dqcp_dmrg|SO5Fock|Zhou\w*|zhou_v0\.0\.\d|n12_\w+|exact_l\w*|review)', p)
    return m.group(1) if m else 'other'
R['fam'] = R.path.map(fam)
print(R.groupby('fam').agg(arrays=('n', 'size'), bad=('n_bad', lambda x: int((x > 0).sum())), maxd=('max_d', 'max')).to_string())
bad = R[R.n_bad > 0]
pd.set_option('display.width', 200, 'display.max_colwidth', 95)
print(bad.assign(p=bad.path.str[-90:])[['p', 'key', 'N', 'g', 'n', 'max_d', 'n_bad']].head(40).to_string())
