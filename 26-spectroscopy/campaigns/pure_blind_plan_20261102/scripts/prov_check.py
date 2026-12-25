# 只读：把本机导出内的 ckpt_sha 对到集群 SSD 的 sha256.txt 与 HDD 的 source.sha256；并做跨文件一致性核对。
import csv, glob, json, os, re, sys, tomllib, collections, datetime as dt
import numpy as np, pandas as pd
A = r'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101'
P = r'E:\CodeXFiles\fuzzy sphere计算事务\pure_blind_plan_20261102\provenance'
I = r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs'
ck = {}; mt = {}; half = {}; stale = {}
for line in open(P + '/cluster_ckpt.tsv', encoding='utf-8', errors='replace'):
    p = line.rstrip('\n').lstrip('\ufeff').split('\t')
    if p[0] == 'CK' and len(p) == 3: ck[p[1]] = p[2]
    elif p[0] == 'MT' and len(p) == 3: mt[p[1]] = int(p[2])
    elif p[0] == 'HALF': half[p[1]] = p[2:]
    elif p[0] == 'STALE': stale[p[1]] = p[2]
hdd = {}
for f in glob.glob(P + '/hdd_source_sha/*'):
    for line in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r'([0-9a-f]{64})\s+\*?(.*)', line.strip())
        if m: hdd[m.group(2)] = m.group(1)
print('SSD ckpt', len(ck), 'mtimes', len(mt), 'HDD paths', len(hdd))
hsha = set(hdd.values()); ssha = set(ck.values())
T = 'Tcc_v0.0.1_20261011/results/'
rows = []
def where(sh):
    return 'SSD' if sh in ssha else ('HDD' if sh in hsha else 'NOT_FOUND')
def tally(N, kind, shas):
    c = collections.Counter(where(s) for s in shas if s)
    rows.append(dict(N=N, kind=kind, n=len([s for s in shas if s]), SSD=c['SSD'], HDD=c['HDD'], NOT_FOUND=c['NOT_FOUND'], null=sum(1 for s in shas if not s)))
for N in range(5, 13):
    m = json.load(open(f'{A}/data/N{N:02d}/blind_inputs/kk/meta.json', encoding='utf-8'))
    tally(N, 'kk_edges', [e.get('ckpt_sha') for e in m['edges']])
    tally(N, 'kk_blocks_result', [b.get('result_ckpt_sha') for b in m['blocks'].values() if b.get('source_window') != 'target'])
    tally(N, 'kk_eig', [b.get('eig_ckpt_sha') for b in m['blocks'].values() if b.get('source_window') != 'target'])
    tally(N, 'kk_calibration', [m['calibration'].get('ckpt_sha')])
    o = json.load(open(f'{A}/data/N{N:02d}/blind_inputs/ope/ope_meta.json', encoding='utf-8'))
    tally(N, 'ope_edges', [e.get('ckpt_sha') for e in o['edges']])
    print(N, 'kk source', str(m.get('source_dir', m.get('run')))[-60:], 'exporter', m.get('exporter'), '| ope', str(o.get('source_dir', o.get('src')))[-60:])
for sec, Ns in (('half', range(5, 12)), ('11', (5, 6, 7))):
    for N in Ns:
        mp = glob.glob(f'{I}/stageB_export_20261021/exportB/{sec}/N{N}/stageB_meta.json')
        if not mp: rows.append(dict(N=N, kind=f'stageB_{sec}', n=0, NOT_FOUND=0)); continue
        m = json.load(open(mp[0], encoding='utf-8'))
        w = m.get('windows', {})
        tally(N, f'stageB_{sec}_windows', [v.get('ckpt_sha') for v in w.values()])
        tally(N, f'stageB_{sec}_kk_edges', [e.get('ckpt_sha') for e in m.get('kk_edges', m.get('edges_kk', []))])
        tally(N, f'stageB_{sec}_ope_edges', [e.get('ckpt_sha') for e in m.get('ope_edges', m.get('edges', []))])
        if N in (5, 11): print(sec, N, 'meta keys', list(m)[:14], 'source', str(m.get('source_dir'))[-70:])
R = pd.DataFrame(rows); R.to_csv(P + '/export_ckpt_vs_source.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 190, 'display.max_rows', 200)
print(R.pivot_table(index='kind', columns='N', values='n', aggfunc='first').to_string())
print('where:'); print(R.groupby('kind')[['n', 'SSD', 'HDD', 'NOT_FOUND', 'null']].sum().to_string())
print(R[R.NOT_FOUND > 0].to_string())
# 产物 mtime 顺序（北京时间）
def t(x): return (dt.datetime.fromtimestamp(x, dt.timezone(dt.timedelta(hours=8)))).strftime('%m-%d %H:%M') if x else ''
rows = []
for N in range(5, 13):
    run = T + ('supp_v027_20261016' if N <= 10 else 'supp_v0116_20261012') + f'/N{N}/'
    d = {5: 'N5', 6: 'N6', 7: 'N7', 8: 'N8', 9: 'N9', 10: 'N10_L4'}.get(N, f'N{N}')
    o = T + ('ope3_20261016/' if N <= 10 else 'ope3_20261012/') + d + '/'; p = T + ('parity_20261016/' if N <= 10 else 'parity_20261013/') + d + '/'
    X = 'Tcc_XY_Missing_20261017/'
    r = dict(N=N, run=mt.get(run + 'summary.tsv'), ope3=mt.get(o + 'ope3_three_point.csv') or mt.get(o + 'ope3.toml'), parity=mt.get(p + 'parity.csv'), join=mt.get(p + 'ope3_phiphi_spin_parity.csv'), fullQ=mt.get(X + f'fullQ/N{N}/xy_blocks_raw.csv') or mt.get(T + 'fullQ_mainchain_20261028/N12/xy_blocks_raw.csv'), half=mt.get(X + f'stageB/half/N{N}/xy_blocks_raw.csv'))
    r['order_ok'] = all(a is None or b is None or a <= b + 60 for a, b in ((r['run'], r['ope3']), (r['run'], r['parity']), (r['ope3'], r['join']), (r['parity'], r['join']), (r['run'], r['fullQ'])))
    r['stale'] = stale.get(f'N{N}'); r['half_cache'] = ' '.join(half.get(f'N{N}', []))
    rows.append({k: (t(v) if k in ('run', 'ope3', 'parity', 'join', 'fullQ', 'half') else v) for k, v in r.items()})
O = pd.DataFrame(rows); O.to_csv(P + '/product_order.csv', index=False, encoding='utf-8-sig'); print(O.to_string())
s = pd.read_csv(P + '/stage_manifest.csv')
s['finished_bj'] = pd.to_numeric(s.finished).map(t)
print(s.pivot_table(index='N', columns='stage', values='finished_bj', aggfunc='first')[['basis', 'spectrum', 'targets', 'kk', 'ope', 'summary']].to_string())
# 跨文件一致性：同一能级在 块谱、宇称、KK 导出、OPE 表中的能量
rows = []
for N in range(5, 13):
    U = f'{A}/data/N{N:02d}/unified/'
    sp = pd.read_csv(U + 'spectrum_all_copies.csv'); pa = pd.read_csv(U + 'parity_all_windows.csv')
    m = json.load(open(f'{A}/data/N{N:02d}/blind_inputs/kk/meta.json', encoding='utf-8'))
    def near(E, ref):
        ref = np.sort(ref); i = np.searchsorted(ref, E); i0 = np.clip(i - 1, 0, len(ref) - 1); i1 = np.clip(i, 0, len(ref) - 1)
        return np.minimum(np.abs(ref[i0] - E), np.abs(ref[i1] - E))
    d_par = near(pa[pa.window == 'block'].energy.values, sp.energy.values).max()
    bl = np.concatenate([np.array(b['energy']) for b in m['blocks'].values() if b.get('source_window') != 'target'])
    d_meta = near(bl, sp.energy.values).max()
    ps = pd.read_csv(U + 'ope_phiphi_spin.csv'); ps = ps[(ps.basis == 'raw') & (~ps.sector.astype(str).str.contains('half'))]
    d_ope = near(ps.energy.dropna().values, np.concatenate([sp.energy.values, pa.energy.values])).max() if len(ps) else np.nan
    rows.append(dict(N=N, g=pd.read_csv(U + 'calibration.csv').g[0], meta_E0=m['calibration'].get('E0'), meta_alpha=m['calibration'].get('alpha'), parity_vs_spec=d_par, kkmeta_vs_spec=d_meta, ope3_vs_spec=d_ope))
C = pd.DataFrame(rows); C.to_csv(P + '/cross_file_consistency.csv', index=False, encoding='utf-8-sig'); print(C.to_string())
# XY 绑定
for N in range(5, 13):
    B = f'{A}/data/N{N:02d}/authoritative/cluster/'
    for rel in (f'Tcc_XY_Missing_20261017/fullQ/N{N}/run_manifest.toml', f'Tcc_v0.0.1_20261011/results/fullQ_mainchain_20261028/N{N}/run_manifest.toml', f'Tcc_XY_Missing_20261017/stageB/half/N{N}/input_binding.toml'):
        if os.path.exists(B + rel):
            t_ = tomllib.load(open(B + rel, 'rb'))
            flat = {k: v for k, v in t_.items() if not isinstance(v, (dict, list))}
            keep = {k: (str(v)[-46:]) for k, v in flat.items() if re.search(r'(?i)run|parity|g$|script|code|tree|ope3|segment|source|commit', k)}
            print(N, rel.split('/')[-1], keep)
