# 盲分析输入逐文件对集群核对：physics/ope/kk 文件的 SHA 要能在集群清单里找到，或可由集群导出 tgz/收据证明。
import csv, hashlib, json, os, re, sys, collections
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
clu = collections.defaultdict(list)
for line in open(A + '/catalog/cluster_small.sha256', encoding='utf-8', errors='replace'):
    m = re.match(r'\\?([0-9a-f]{64})[ *]{2}(.*)', line.rstrip('\r\n'))
    if m: clu[m.group(1)].append(m.group(2))
def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
rows = []
for N in range(5, 13):
    for k in ('kk', 'physics', 'ope'):
        base = f'{A}/data/N{N:02d}/blind_inputs/{k}'
        for dp, _, fn in os.walk(base):
            for f in fn:
                p = os.path.join(dp, f); h = sha(p); rel = os.path.relpath(p, base).replace('\\', '/')
                hit = clu.get(h, [])
                # 优先报告本 N 的权威路径
                best = next((x for x in hit if re.search(rf'(/|^)N{N}(_L4)?(/|$)', x)), hit[0] if hit else '')
                rows.append((N, k, rel, h, bool(hit), best))
with open(A + '/catalog/blind_inputs_vs_cluster.csv', 'w', encoding='utf-8-sig', newline='') as g:
    w = csv.writer(g); w.writerow(['N', 'kind', 'relpath', 'sha256', 'found_on_cluster', 'cluster_path']); w.writerows(rows)
c = collections.Counter((r[0], r[1], r[4]) for r in rows)
for k in sorted(c): print(k, c[k])
miss = [r for r in rows if not r[4] and not r[2].endswith('.f64')]
print('non-bin missing:')
for r in miss[:60]: print(r[0], r[1], r[2])
# meta 内 bin sha 自校验
bad = 0; tot = 0
for N in range(5, 13):
    meta = json.load(open(f'{A}/data/N{N:02d}/blind_inputs/kk/meta.json', encoding='utf-8'))
    for e in meta['edges']:
        p = f"{A}/data/N{N:02d}/blind_inputs/kk/{e['bin']}"
        tot += 1
        if sha(p) != e['bin_sha256']: bad += 1; print('BAD', N, e['bin'])
    mo = f'{A}/data/N{N:02d}/blind_inputs/ope/ope_meta.json'
    if os.path.exists(mo):
        m = json.load(open(mo, encoding='utf-8'))
        for e in m.get('edges', []):
            q = f"{A}/data/N{N:02d}/blind_inputs/ope/{e['bin']}"
            tot += 1
            if 'bin_sha256' in e and sha(q) != e['bin_sha256']: bad += 1; print('BAD', N, e['bin'])
print('bin self-check total', tot, 'bad', bad)
