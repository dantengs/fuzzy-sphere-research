# 本地 ↔ 集群 SHA 比对。输出：
#  catalog/cluster_vs_local_by_root.csv  各集群目录的已同步比例
#  catalog/authoritative_tcc_files.csv   Tcc 权威小文件在本地的同步情况
#  catalog/local_name_conflicts.csv      同 N、同相对路径尾部但 SHA 不同的文件（疑似不一致）
import csv, os, re, sys, collections, json
a = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cat = a + '/catalog/'
local = list(csv.DictReader(open(cat + 'local_sha256.tsv', encoding='utf-8'), delimiter='\t'))
lsha = collections.defaultdict(list)
for r in local:
    lsha[r['sha256']].append(r['path'])
clu = {}
for line in open(cat + 'cluster_small.sha256', encoding='utf-8', errors='replace'):
    m = re.match(r'\\?([0-9a-f]{64})[ *]{2}(.*)', line.rstrip('\r\n'))
    if not m:
        print('bad line', repr(line[:90])); continue
    h, p = m.groups()
    clu[p] = h
print('cluster hashed', len(clu), 'local', len(local))
IGN = re.compile(r'(sha256\.txt|\.lock$|\.out$|\.err$|\.log$|Project\.toml$|Manifest\.toml$|/code|/logs/|\.sbatch$|\.jl$|\.sh$|\.py$)')
agg = collections.defaultdict(lambda: [0, 0, 0, 0])
for p, h in clu.items():
    parts = p.split('/')
    k = '/'.join(parts[:3] if parts[0] in ('Tcc_v0.0.1_20261011', 'review') else parts[:1])
    a_ = agg[k]; a_[0] += 1
    if h in lsha: a_[1] += 1
    if not IGN.search(p) and p.endswith(('.csv', '.tsv', '.toml', '.json')):
        a_[2] += 1
        if h in lsha: a_[3] += 1
with open(cat + 'cluster_vs_local_by_root.csv', 'w', encoding='utf-8-sig', newline='') as g:
    w = csv.writer(g); w.writerow(['cluster_root', 'hashed_files', 'found_locally', 'data_files', 'data_found_locally'])
    for k in sorted(agg): w.writerow([k] + agg[k])
for k in sorted(agg, key=lambda k: -agg[k][2])[:70]:
    print(f"{agg[k][2]:6d} {agg[k][3]:6d} {agg[k][0]:6d} {agg[k][1]:6d}  {k}")
# 权威 Tcc 目录
T = 'Tcc_v0.0.1_20261011/results/'
AUTH = {}
for N in range(5, 11):
    AUTH[N] = [T + f'supp_v027_20261016/N{N}/', T + (f'ope3_20261016/N{N}/' if N < 10 else 'ope3_20261016/N10_L4/'),
               T + (f'parity_20261016/N{N}/' if N < 10 else 'parity_20261016/N10_L4/')]
AUTH[11] = [T + 'supp_v0116_20261012/N11/', T + 'ope3_20261012/N11/', T + 'parity_20261013/N11/']
AUTH[12] = [T + 'supp_v0116_20261012/N12/', T + 'ope3_20261012/N12/', T + 'parity_20261013/N12/', T + 'fullQ_mainchain_20261028/N12/']
for N in range(5, 12): AUTH[N].append(f'Tcc_XY_Missing_20261017/fullQ/N{N}/')
rows = []
for N, ds in AUTH.items():
    for d in ds:
        n = 0
        for p, h in clu.items():
            if p.startswith(d):
                n += 1
                if p.endswith(('.csv', '.tsv', '.toml', '.json')) and not IGN.search(p):
                    rows.append((N, d, p[len(d):], h, h in lsha, len(lsha.get(h, []))))
        print('AUTH', N, d, 'cluster files', n)
with open(cat + 'authoritative_tcc_files.csv', 'w', encoding='utf-8-sig', newline='') as g:
    w = csv.writer(g); w.writerow(['N', 'cluster_dir', 'relpath', 'sha256', 'found_locally', 'n_local_copies']); w.writerows(rows)
c = collections.Counter((r[0], r[4]) for r in rows)
print(sorted(c.items()))
miss = collections.Counter()
for r in rows:
    if not r[4]: miss[(r[0], re.sub(r'L\d+|s\d_s\d|r\d', '*', r[2]))] += 1
print('MISSING patterns');
for k, v in sorted(miss.items(), key=lambda kv: (kv[0][0], -kv[1]))[:70]: print(k, v)
