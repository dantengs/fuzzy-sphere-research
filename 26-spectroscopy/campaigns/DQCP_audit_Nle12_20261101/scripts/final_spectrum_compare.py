# 最终谱比对：每张旧表与同 (N,g) 的 Tcc 标杆比（权威生产 run 或本机同 g 重算），并查 C2/L 标签错误与缺态。
import csv, glob, json, os, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from speclib import *
D = A + '/data/'
man = list(csv.DictReader(open(A + '/catalog/file_manifest.csv', encoding='utf-8-sig')))
REFS = {}  # (N, 'g-string') -> dict
def mkref(N, g, tsv, src):
    R = pd.read_csv(tsv, sep='\t'); R['C2i'] = R.C2.round().astype(int)
    E0 = float(R[(R.C2i == 0) & (R.L == 0)].energy.min()); EJ = float(R[(R.C2i == 3) & (R.L == 1)].energy.min()); a = 2 / (EJ - E0)
    win = {(int(L), int(c)): np.sort(x.energy.values) for (L, c), x in R.groupby(['L', 'C2i'])}
    allL = {int(L): np.sort(x.energy.values) for L, x in R.groupby('L')}
    blocks = {}
    for (sa, sb, L, X), x in R.groupby(['sA', 'sB', 'L', 'X']):
        blocks[(int(sa), int(sb), int(L), int(X))] = np.sort(x.energy.values)
    # 本机重算的窗口可能较小：比较上限取 Δ=5.9 与各扇区窗口顶端的较小者（扇区未满时）
    top = [x.energy.max() for _, x in R.groupby(['sA', 'sB', 'L', 'X']) if len(x) < x.sector_dim.max()]
    Ecut = min([E0 + 5.9 / a] + top)
    REFS[(N, g)] = dict(N=N, g=g, E0=E0, alpha=a, win=win, allL=allL, blocks=blocks, Ecut=Ecut, Lmax=int(R.L.max()), src=src, R=R)
for N in range(5, 13):
    p = f'{A}/data/N{N:02d}/authoritative/cluster/Tcc_v0.0.1_20261011/results/' + ('supp_v027_20261016' if N <= 10 else 'supp_v0116_20261012') + f'/N{N}/spectrum.tsv'
    mkref(N, g_star(N), p, 'tcc_production')
for d in glob.glob(A + '/compare/local_tcc_legacy_g/N*_g*'):
    m = re.search(r'N(\d+)_g([\d.]+)$', d)
    t = d + '/run/spectrum.tsv'
    if m and os.path.exists(t): mkref(int(m.group(1)), float(m.group(2)), t, 'tcc_v027_local_same_g')
print('references', sorted((k[0], round(k[1], 6), v['src'][:9]) for k, v in REFS.items()))
MODE = {'mode', 'mode_index', 'K2', 'k2', 'sigmaE', 'threshold', 'energy_mixing_residual', 'Hmixres', 'projected_mode', 'projected_index', 'K2_expectation', 'lambda_canonical', 'ratio', 'signed_amplitude_arbitrary_phase', 'signed_amplitude_stored_gauge', 'Delta_mixing_residual', 'energy_variance', 'dominant_weight', 'dominant_raw_index'}
FIXT = re.compile(r'(?i)blind_full_test|negative_tests|test_fixture|fixture|synthetic|checkpoint_empty|wrong_parameters')
HALF = re.compile(r'(?i)half|odd_N\d+_raw|[\\/_]half_')
def pick_ref(N, sub, gcol):
    cands = [v for k, v in REFS.items() if k[0] == N]
    if not cands: return None, 'no_ref_for_N'
    vac = sub[(sub.L == 0) & (sub.C2 == 0)]
    best = None
    for r in cands:
        if len(vac):
            dE = abs(float(vac.E.min()) - r['E0'])
            if dE < 2e-5 and (best is None or dE < best[0]): best = (dE, r)
        elif np.isfinite(gcol) and abs(gcol - r['g']) < 2e-5:
            return r, 'by_g_col'
    if best: return best[1], 'by_E0'
    # 无真空行：比中位差，选最小
    res = []
    for r in cands:
        s = sub[sub.E < r['Ecut']]
        d = []
        for L, c, E in zip(s.L, s.C2, s.E):
            k = (int(L), int(c))
            if k in r['win']:
                a = r['win'][k]; i = np.searchsorted(a, E); d.append(np.min(np.abs(a[max(i - 1, 0):i + 1] - E)))
        if d: res.append((float(np.median(d)), r))
    if res:
        res.sort(key=lambda x: x[0])
        if res[0][0] < 2e-6: return res[0][1], 'by_median'
    return None, 'no_ref_same_g'
def compare(r, sub):
    s = sub[(sub.E <= r['Ecut']) & (sub.L <= r['Lmax'])]
    d = []; wrong = []; out = []
    for L, c, E in zip(s.L, s.C2, s.E):
        L = int(L); c = int(c); k = (L, c)
        dd = np.inf
        if k in r['win']:
            a = r['win'][k]; i = np.searchsorted(a, E); dd = float(np.min(np.abs(a[max(i - 1, 0):i + 1] - E)))
        if dd > 1e-6 and L in r['allL']:
            a = r['allL'][L]; i = np.searchsorted(a, E); d2 = float(np.min(np.abs(a[max(i - 1, 0):i + 1] - E)))
            if d2 <= 1e-6:
                c2ref = r['R'][(r['R'].L == L) & ((r['R'].energy - E).abs() <= 1e-6)].C2i.unique().tolist()
                wrong.append((L, c, round(E, 7), c2ref)); continue
        if np.isfinite(dd): d.append(dd)
        else: out.append((L, c, round(E, 6)))
    d = np.array(d) if d else np.array([0.0])
    off = [x for x in d if x > 1e-6]
    return dict(n_cmp=len(s), max_dE=float(d.max()), med_dE=float(np.median(d)), n_gt_1e8=int((d > 1e-8).sum()), n_gt_1e6=int((d > 1e-6).sum()), n_C2_label_wrong=len(wrong), wrong_examples=json.dumps(wrong[:5]), n_no_ref_key=len(out), no_ref_examples=json.dumps(out[:5]))
def missing_levels(r, sub):
    # 有块键的表：Tcc 该块窗口内低于表内最高能量的能级是否都在
    if not sub.sA.notna().any(): return np.nan
    miss = 0
    hasX = sub.X.notna().any()
    keys = ['sA', 'sB', 'L', 'X'] if hasX else ['sA', 'sB', 'L']
    for kv, x in sub.groupby(keys):
        ks = [k for k in r['blocks'] if k[:len(kv)] == tuple(int(v) for v in kv)]
        if not ks: continue
        ref = np.sort(np.concatenate([r['blocks'][k] for k in ks]))
        top = min(x.E.max(), r['Ecut'])
        for e in ref[ref < top - 1e-6]:
            if np.min(np.abs(x.E.values - e)) > 1e-6: miss += 1
    return miss
rows = []
for m in man:
    rel = m['copy_path']; name = rel.rsplit('__', 1)[-1]; p = D + rel
    if not name.lower().endswith(('.csv', '.tsv')) or int(m['size']) > 200e6: continue
    try: head = read_table(p, nrows=2)
    except Exception: continue
    cols = set(head.columns)
    if pick(list(cols), *ECOL) is None: continue
    is_mode = bool(cols & MODE)
    try: can = to_canonical(read_table(p), p)
    except Exception: continue
    if can is None: continue
    Ncol = sorted(set(int(x) for x in can.N.dropna().unique())) if can.N.notna().any() else []
    Ns = Ncol or ([int(m['N'])] if m['N'].isdigit() else [])
    orig = open(p, 'rb').read(0)
    for N in Ns:
        sub = can if not Ncol else can[can.N == N]
        rec = dict(sha8=m['sha256'][:8], family=m['family'], version=m['version'], name=name, N=N, rows=len(sub), n_orig=m['n_original_paths'], kind='mode_table' if is_mode else 'raw_levels', orig_paths=m['original_paths'][:300], copy_path=rel)
        rec['g_col'] = float(sub.g.dropna().iloc[0]) if sub.g.notna().any() else np.nan
        vac = sub[(sub.L == 0) & (sub.C2 == 0)]
        rec['E_vac'] = float(vac.E.min()) if len(vac) else np.nan
        rec['max_H_res'] = float(sub.H_res.max()) if sub.H_res.notna().any() else np.nan
        rec['max_C2_res'] = float(sub.C2_res.max()) if sub.C2_res.notna().any() else np.nan
        hay = m['original_paths'] + name
        if FIXT.search(hay): rec['verdict'] = 'test_fixture_excluded'; rows.append(rec); continue
        if re.search(r'nm9_edf2e09', hay) or set(['representation', 'charge_q1']) <= cols: rec['verdict'] = 'other_model_O5_excluded'; rows.append(rec); continue
        if is_mode: rec['verdict'] = 'KK_mode_table_not_raw'; rows.append(rec); continue
        if HALF.search(hay) and not sub.sA.notna().any(): rec['verdict'] = 'half_sector_see_half_compare'; rows.append(rec); continue
        if not (5 <= N <= 12): rec['verdict'] = 'N_below_5_see_ED'; rows.append(rec); continue
        ref, how = pick_ref(N, sub, rec['g_col'])
        if ref is None:
            rec['verdict'] = how; rows.append(rec); continue
        rec['ref'] = ref['src']; rec['ref_g'] = ref['g']; rec['ref_how'] = how; rec['dE0'] = rec['E_vac'] - ref['E0'] if len(vac) else np.nan
        rec.update(compare(ref, sub)); rec['n_missing_in_block'] = missing_levels(ref, sub)
        v = 'agree'
        if rec['n_C2_label_wrong'] > 0: v = 'C2_LABEL_WRONG'
        elif rec['n_gt_1e6'] > 0: v = 'ENERGY_DISAGREE'
        elif rec.get('n_missing_in_block', 0) and rec['n_missing_in_block'] > 0: v = 'MISSING_LEVELS'
        elif rec['n_gt_1e8'] > 0: v = 'agree_1e-6'
        else: v = 'agree_1e-8'
        rec['verdict'] = v
        rows.append(rec)
o = pd.DataFrame(rows)
o.to_csv(A + '/compare/spectrum_final_vs_tcc.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 200, 'display.max_rows', 400, 'display.max_colwidth', 36)
print(o.verdict.value_counts().to_string())
print(o.groupby(['family', 'version', 'verdict']).agg(n=('rows', 'size'), maxdE=('max_dE', 'max'), Ns=('N', lambda s: ','.join(map(str, sorted(set(s)))))).reset_index().to_string())
