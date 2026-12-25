# 建立按 N 分类的数据副本（原文件只读、不删除）。
#  data/N{NN}/authoritative/cluster/...   从集群打包下载的 Tcc 权威文本数据（逐文件对集群 SHA）
#  data/N{NN}/blind_inputs/{kk,physics,ope}  盲分析输入副本
#  data/N{NN}/raw/<family>__<version>/<quantity>/<sha8>__<name>  本地全部版本的去重副本
#  data/multi_N/raw/...                  跨 N 的表
#  catalog/file_manifest.csv             sha → 副本路径 → 全部原路径
import csv, hashlib, os, re, shutil, sys, tarfile, collections, json
from concurrent.futures import ThreadPoolExecutor
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cat = A + '/catalog/'; D = A + '/data/'
PULL = sys.argv[1]
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
clu = {}
for line in open(cat + 'cluster_small.sha256', encoding='utf-8', errors='replace'):
    m = re.match(r'\\?([0-9a-f]{64})[ *]{2}(.*)', line.rstrip('\r\n'))
    if m: clu[m.group(2)] = m.group(1)
# 1 权威文本
auth_report = []
for N in range(5, 13):
    base = f'{D}N{N:02d}/authoritative/cluster/'
    os.makedirs(base, exist_ok=True)
    with tarfile.open(f'{PULL}/N{N}.tgz') as t:
        t.extractall(base, filter='data')
    n = bad = 0
    for dp, _, fn in os.walk(base):
        for f in fn:
            p = os.path.join(dp, f); rel = os.path.relpath(p, base).replace('\\', '/')
            h = sha(p); ok = clu.get(rel) == h
            n += 1; bad += (not ok)
            auth_report.append((N, rel, h, ok))
    print('authoritative', N, n, 'mismatch', bad)
with open(cat + 'authoritative_copy_check.csv', 'w', encoding='utf-8-sig', newline='') as g:
    w = csv.writer(g); w.writerow(['N', 'cluster_path', 'sha256', 'matches_cluster']); w.writerows(auth_report)
# 2 盲分析输入
OP = r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_formal_v050_N12main_20261028\inputs'
LATEST = r'E:\CodeXFiles\fuzzy sphere计算事务\N12_latest_blind_20261028\inputs\ope\N12'
sum_ = collections.Counter()
for N in range(5, 13):
    for k in ('kk', 'physics', 'ope'):
        src = LATEST if (k == 'ope' and N == 12) else f'{OP}\\{k}\\N{N}'
        dst = f'{D}N{N:02d}/blind_inputs/{k}'
        if not os.path.isdir(src):
            print('MISSING', src); continue
        if not os.path.exists(dst):
            shutil.copytree(src, dst)
        for dp, _, fn in os.walk(dst):
            sum_[(N, k)] += len(fn)
print(sorted(sum_.items()))
# 3 本地全部版本去重副本
R = list(csv.DictReader(open(cat + 'local_classified.csv', encoding='utf-8-sig')))
KEEP_EXT = {'.csv', '.tsv', '.toml', '.json', '.ndjson', '.f64', '.bin', '.jls', '.npz', '.npy', '.xlsx'}
NTOK = re.compile(r'(?:^|[\\/_\-.])(?:N|n|nm|norb|N_)(\d{1,2})(?=$|[\\/_\-.]|[a-z]*[\\/_.])')
FAM_OK = lambda f: f not in ('test_fixture', 'derived_manuscript', 'derived_bootstrap', '')
groups = collections.defaultdict(list); first = {}
for r in R:
    p = r['path']; ext = os.path.splitext(p)[1].lower()
    if r['cls'] == 'data' and r['family']:
        pass
    elif r['cls'] == 'other_file' and ext in KEEP_EXT and FAM_OK(r['family']):
        r = dict(r); r['quantity'] = 'other'
        toks = [int(m) for m in NTOK.findall(p) if 3 <= int(m) <= 12]
        r['N'] = toks[-1] if toks else 'multi'
    else:
        continue
    if r['family'] in ('derived_manuscript', 'test_fixture'): continue
    groups[r['sha256']].append(r['path'])
    first.setdefault(r['sha256'], r)
print('unique files to copy', len(first), 'GB', round(sum(int(r['size']) for r in first.values()) / 1e9, 2))
def copy1(item):
    h, r = item
    N = r['N']; base = f'multi_N' if N in ('multi', '') else f'N{int(N):02d}'
    name = os.path.basename(r['path'])
    fam = re.sub(r'[^\w.\-]', '_', f"{r['family']}__{r['version']}")[:60]
    rel = f"{base}/raw/{fam}/{r['quantity']}/{h[:8]}__{name}"[:220]
    dst = D + rel
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if not os.path.exists(dst):
        shutil.copyfile(r['path'], dst)
    ok = os.path.getsize(dst) == int(r['size'])
    return h, rel, ok
with ThreadPoolExecutor(8) as ex: res = list(ex.map(copy1, first.items()))
bad = [x for x in res if not x[2]]
print('copied', len(res), 'size mismatches', len(bad))
with open(cat + 'file_manifest.csv', 'w', encoding='utf-8-sig', newline='') as g:
    w = csv.writer(g); w.writerow(['sha256', 'size', 'N', 'family', 'version', 'quantity', 'copy_path', 'n_original_paths', 'original_paths'])
    for h, rel, ok in res:
        r = first[h]
        w.writerow([h, r['size'], r['N'], r['family'], r['version'], r['quantity'], rel, len(groups[h]), ' | '.join(groups[h][:12])])
c = collections.Counter(); s = collections.Counter()
for h, rel, ok in res:
    r = first[h]; k = str(r['N']); c[k] += 1; s[k] += int(r['size'])
print({k: (c[k], round(s[k] / 1e9, 3)) for k in sorted(c)})
