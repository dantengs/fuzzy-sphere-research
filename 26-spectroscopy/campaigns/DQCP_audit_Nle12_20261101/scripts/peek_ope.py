# 查看各版本 OPE 输出的格式与所在目录（只打印列名与少量非 paper 字段）。
import csv, os, re, sys, collections
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
man = list(csv.DictReader(open(A + '/catalog/file_manifest.csv', encoding='utf-8-sig')))
pat = re.compile(r'(?i)ope|phi_phi|phiphi|lambda|tower|three_point|results\.toml|f_phi')
seen = collections.defaultdict(list)
for m in man:
    name = m['copy_path'].rsplit('__', 1)[-1]
    if m['family'] in ('blindpd', 'tcc_release', 'tcc_audit', 'derived_analysis', 'test_fixture', ''): continue
    if not pat.search(name): continue
    if name.endswith(('.f64', '.jls', '.json')): continue
    seen[(m['family'], m['version'], name)].append(m)
for k in sorted(seen):
    v = seen[k]; ex = v[0]
    Ns = sorted(set(x['N'] for x in v))
    hdr = ''
    try:
        with open(A + '/data/' + ex['copy_path'], encoding='utf-8-sig', errors='replace') as f: hdr = f.readline().strip()
    except OSError: pass
    print(k[0][:10], k[1][:22], k[2][:36], len(v), ','.join(Ns)[:24], '|', re.sub(r'paper[^,]*', '<p>', hdr)[:120])
