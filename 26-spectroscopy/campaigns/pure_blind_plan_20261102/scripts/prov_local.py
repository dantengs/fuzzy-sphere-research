# 只读：从本机副本的 manifest 与两本台账整理作业和产出。不读论文相关文件。
import json, os, re, tomllib
import pandas as pd
A = r'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101'
OUT = r'E:\CodeXFiles\fuzzy sphere计算事务\pure_blind_plan_20261102\provenance'
os.makedirs(OUT, exist_ok=True)
rows = []
for N in range(5, 13):
    d = 'supp_v027_20261016' if N <= 10 else 'supp_v0116_20261012'
    B = f'{A}/data/N{N:02d}/authoritative/cluster/Tcc_v0.0.1_20261011/results/{d}/N{N}/'
    m = tomllib.load(open(B + 'manifest.toml', 'rb'))
    for k, v in m['stages'].items():
        rows.append(dict(N=N, stage=k, version=v.get('producer_version'), commit=str(v.get('producer_commit'))[:7], status=v.get('status'), finished=str(v.get('finished')), wall_s=v.get('wall_s'), peak_gib=v.get('peak_rss_gib'), states=v.get('states'), config_digest=str(v.get('config_digest'))[:8]))
    print(N, 'top', m.get('tcc_version'), str(m.get('git_commit'))[:7], 'physics', str(m.get('physics_digest'))[:8], 'stage keys', list(m['stages']['spectrum'].keys())[:14] if N == 5 else '')
s = pd.DataFrame(rows); s.to_csv(OUT + '/stage_manifest.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 200, 'display.max_rows', 100)
print(s.pivot_table(index='N', columns='stage', values='finished', aggfunc='first').to_string())
print(s.pivot_table(index='N', columns='stage', values='wall_s', aggfunc='first').round(0).to_string())
# 两本台账：只列与 N≤12 结果相关的批次和作业，note 截短，去掉含论文字样的句子
def clean(x):
    x = str(x or '')
    return re.sub(r'[^。]*(论文|原文|Table|解盲|paper)[^。]*。?', '', x)[:150]
for name, p in (('main', r'E:\CodeXFiles\fuzzy sphere计算事务\DQCP_ledger\ledger.toml'), ('supp', r'E:\CodeXFiles\DQCP_vstmixing\supplement_plan_20261029\ledger.toml')):
    L = tomllib.load(open(p, 'rb'))
    r = []
    for b in L.get('batch', []):
        for j in b.get('job', []) or [{}]:
            r.append(dict(ledger=name, batch=b['id'], ws=b.get('ws'), date=b.get('date'), title=clean(b.get('title')), job=j.get('id'), jname=clean(j.get('name')), status=j.get('status'), node=j.get('node'), end=j.get('end'), note=clean(j.get('note')), flow=clean(j.get('flow'))))
    pd.DataFrame(r).to_csv(f'{OUT}/ledger_jobs_{name}.csv', index=False, encoding='utf-8-sig')
    print(name, 'batches', len(L.get('batch', [])), 'rows', len(r))
    if name == 'supp':
        for b in L['batch']:
            print('  ', b['id'], '|', b.get('date'), '|', b.get('status'), '|', clean(b.get('title'))[:70], '| jobs', [j.get('id') for j in b.get('job', [])][:12])
