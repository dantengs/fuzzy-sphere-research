# 只读：stageB 导出的 KK/OPE 边 SHA、N12 能量差的来源、半整数对整数 T14 的物理约束、fullQ 绑定的 parity SHA、输入文件在集群的路径。
import csv, glob, hashlib, json, os, re, tomllib, collections
import numpy as np, pandas as pd
A = r'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101'
P = r'E:\CodeXFiles\fuzzy sphere计算事务\pure_blind_plan_20261102\provenance'
I = r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs'
ck = set();
for line in open(P + '/cluster_ckpt.tsv', encoding='utf-8', errors='replace'):
    p = line.rstrip('\n').lstrip('\ufeff').split('\t')
    if p[0] == 'CK' and len(p) == 3: ck.add(p[2])
hd = set()
for f in glob.glob(P + '/hdd_source_sha/*'):
    for line in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r'([0-9a-f]{64})\s', line)
        if m: hd.add(m.group(1))
def where(s): return 'SSD' if s in ck else 'HDD' if s in hd else 'NOT_FOUND' if s else 'null'
m = json.load(open(f'{I}/stageB_export_20261021/exportB/half/N8/stageB_meta.json', encoding='utf-8'))
print('kk_edges type', type(m['kk_edges']).__name__, 'sample', str(list(m['kk_edges'].items())[0] if isinstance(m['kk_edges'], dict) else m['kk_edges'][0])[:220])
print('ope_edges sample', str(list(m['ope_edges'].items())[0] if isinstance(m['ope_edges'], dict) else m['ope_edges'][0])[:220])
rows = []
for sec, Ns in (('half', range(5, 12)), ('11', (5, 6, 7))):
    for N in Ns:
        m = json.load(open(f'{I}/stageB_export_20261021/exportB/{sec}/N{N}/stageB_meta.json', encoding='utf-8'))
        for kind in ('kk_edges', 'ope_edges', 'kk_modes', 'windows'):
            v = m.get(kind, {})
            items = v.values() if isinstance(v, dict) else v
            c = collections.Counter(where(x.get('ckpt_sha') if isinstance(x, dict) else None) for x in items)
            rows.append(dict(sector=sec, N=N, kind=kind, **c))
R = pd.DataFrame(rows).fillna(0); R.to_csv(P + '/stageB_ckpt_vs_source.csv', index=False, encoding='utf-8-sig')
print(R.to_string())
# rawtarget
for N in range(5, 12):
    ps = glob.glob(f'{I}/stageB_rawtarget_20261023/half/N{N}/export/*.json')
    if ps:
        j = json.load(open(ps[0], encoding='utf-8'))
        print('rawtarget', N, os.path.basename(ps[0]), [k for k in j][:10], str(j.get('source_dir', j.get('source')))[-60:])
# N12 能量差
U = f'{A}/data/N12/unified/'
sp = pd.read_csv(U + 'spectrum_all_copies.csv'); pa = pd.read_csv(U + 'parity_all_windows.csv')
ps = pd.read_csv(U + 'ope_phiphi_spin.csv'); print('N12 sectors', ps.groupby(['sector', 'basis']).size().to_dict())
x = ps[(ps.basis == 'raw') & (~ps.sector.astype(str).str.contains('half'))].dropna(subset=['energy'])
ref = np.concatenate([sp.energy.values, pa.energy.values])
x = x.assign(d=[np.min(np.abs(ref - e)) for e in x.energy])
print(x.sort_values('d', ascending=False).head(6)[['sector', 'basis', 'spin', 'state', 'C2', 'energy', 'd', 'note']].to_string())
print('rows d>1e-7:', int((x.d > 1e-7).sum()), 'of', len(x), x[x.d > 1e-7].groupby(['spin', 'C2']).size().to_dict())
# 半整数物理约束：f_T_half 与整数 T14；φφJ 两条来源
rows = []
for N in range(5, 13):
    run = 'supp_v027_20261016' if N <= 10 else 'supp_v0116_20261012'
    t = tomllib.load(open(f'{A}/data/N{N:02d}/authoritative/cluster/Tcc_v0.0.1_20261011/results/{run}/N{N}/ope/ope.toml', 'rb'))
    n = pd.read_csv(f'{A}/data/N{N:02d}/unified/ope_named.csv'); n = n[n.basis == 'raw'].set_index('channel').value
    ps = pd.read_csv(f'{A}/data/N{N:02d}/unified/ope_phiphi_spin.csv')
    h = ps[ps.sector.astype(str).str.contains('half') & (ps.basis == 'raw')]
    jr = h[(h.spin == 1) & (h.C2.round() == 3)].sort_values('energy')
    tr = h[(h.spin == 0) & (h.C2.round() == 5)].sort_values('energy')
    rows.append(dict(N=N, T_run_half=t.get('f_phi_phi_T_half'), T_ope3_int=float(n['phi_phi_T14_Gamma2']), dT=t.get('f_phi_phi_T_half') - float(n['phi_phi_T14_Gamma2']), half_phi_minus_int=t.get('half_vs_integer_phi_energy_difference'), J_run=t.get('f_phi_phi_J'), J_ope3_half=jr.lambda_canonical.iloc[0] / np.sqrt(2) if len(jr) else np.nan, T_ope3_half=tr.lambda_canonical.iloc[0] if len(tr) else np.nan, half_E_J=jr.energy.iloc[0] if len(jr) else np.nan, run_half_current=t.get('half_current_energy')))
H = pd.DataFrame(rows); H['dJ'] = H.J_ope3_half - H.J_run; H['dEJ'] = H.half_E_J - H.run_half_current; H['dT_half'] = H.T_ope3_half - H.T_run_half
H.to_csv(P + '/half_cross_checks.csv', index=False, encoding='utf-8-sig')
print(H[['N', 'T_run_half', 'dT', 'half_phi_minus_int', 'J_run', 'dJ', 'dT_half', 'dEJ']].to_string(float_format=lambda x: f'{x:.3e}' if abs(x) < 1e-2 else f'{x:.6f}'))
# stageB half 与 ope3 half 的矩阵元对比：xy 生产行
# fullQ 绑定的 parity SHA
for N in range(5, 13):
    B = f'{A}/data/N{N:02d}/authoritative/cluster/'
    fq = glob.glob(B + f'Tcc_XY_Missing_20261017/fullQ/N{N}/run_manifest.toml') + glob.glob(B + f'Tcc_v0.0.1_20261011/results/fullQ_mainchain_20261028/N{N}/run_manifest.toml')
    t = tomllib.load(open(fq[0], 'rb'))
    d = {5: 'parity_20261016/N5', 6: 'parity_20261016/N6', 7: 'parity_20261016/N7', 8: 'parity_20261016/N8', 9: 'parity_20261016/N9', 10: 'parity_20261016/N10_L4', 11: 'parity_20261013/N11', 12: 'parity_20261013/N12'}[N]
    pk = B + 'Tcc_v0.0.1_20261011/results/' + d + '/parity_kk.csv'
    print('fullQ N', N, 'parity_kk bound', t.get('parity_sha256') == hashlib.sha256(open(pk, 'rb').read()).hexdigest(), 'parity path', str(t.get('parity'))[-50:])
# 盲输入 physics 文件来自哪个集群目录
b = pd.read_csv(A + '/catalog/blind_inputs_vs_cluster.csv', encoding='utf-8-sig')
x = b[(b.kind == 'physics')]
x = x.assign(root=x.cluster_path.fillna('').str.extract(r'results/([^/]+/[^/]+)')[0], base=x.relpath)
print(x.groupby(['N', 'root']).size().to_string())
