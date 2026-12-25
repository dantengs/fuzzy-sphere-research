# 用审查后的去重数据组装正式盲分析输入与配置（代码 v0.5.0 不改；规则与 blind_v8 相同，只改输入路径与 run_id）。
import hashlib, json, os, re, shutil, sys, collections
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__))).replace('\\', '/')
B = A + '/blind'
for k in ('kk', 'physics', 'ope'):
    for N in range(5, 13):
        src = f'{A}/data/N{N:02d}/blind_inputs/{k}'; dst = f'{B}/inputs/{k}/N{N}'
        if not os.path.isdir(dst):
            shutil.copytree(src, dst)
cfg = json.load(open(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_formal_v050_N12main_20261028\config\blind_v8.json', encoding='utf-8'))
cfg['run_id'] = 'blind_audit_v1_20261101'
cfg['status'] = 'v0.5.0 official rule set (descendant_span_v1 option B). Inputs = audit deduplicated store (each N5-12 input file SHA-verified against the cluster; N12 = 3889 main chain, parity 3675, ope3 3663, fullQ 5813). Rules identical to blind_v8; code unchanged.'
cfg['kk_export'] = f'{B}/inputs/kk'
cfg['physics'] = f'{B}/inputs/physics'
cfg['ope_export'] = f'{B}/inputs/ope'
cfg['ope_fullq_rows_extra'] = {'11': f'{B}/inputs/ope/N11/xy_blocks_raw.csv', '12': f'{B}/inputs/ope/N12/xy_blocks_raw.csv'}
os.makedirs(B + '/config', exist_ok=True)
json.dump(cfg, open(B + '/config/blind_audit_v1.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=2)
c85 = dict(cfg); c85['run_id'] = 'blind_audit_v1_gate085_20261101'; c85['raw_class_weight'] = 0.85
c85['raw_class_rule'] = dict(cfg['raw_class_rule']); c85['raw_class_rule']['gate'] = 0.85
c85['status'] = 'sensitivity only: same as blind_audit_v1 except raw gate 0.85'
json.dump(c85, open(B + '/config/blind_audit_v1_gate085.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=2)
# 与 blind_v8 的字段差异
v8 = json.load(open(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_formal_v050_N12main_20261028\config\blind_v8.json', encoding='utf-8'))
print('changed keys vs blind_v8:', [k for k in cfg if cfg[k] != v8.get(k)])
print(os.path.exists(f'{B}/inputs/ope/N12/xy_blocks_raw.csv'), sorted(os.listdir(f'{B}/inputs/ope/N12'))[:6])
# stageB 输入逐文件对集群
clu = collections.defaultdict(list)
for line in open(A + '/catalog/cluster_small.sha256', encoding='utf-8', errors='replace'):
    m = re.match(r'\\?([0-9a-f]{64})[ *]{2}(.*)', line.rstrip('\r\n'))
    if m: clu[m.group(1)].append(m.group(2))
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
root = r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs'
for sub in ('stageB_export_20261021', 'stageB_rawtarget_20261023', 'stageB_production_rows_20261023', 'stageB_imagenorm_20261022'):
    n = hit = 0; miss = []
    for dp, _, fn in os.walk(os.path.join(root, sub)):
        for f in fn:
            p = os.path.join(dp, f); n += 1
            if sha(p) in clu: hit += 1
            else: miss.append(os.path.relpath(p, root))
    print(sub, 'files', n, 'on_cluster', hit, 'missing e.g.', miss[:5])
