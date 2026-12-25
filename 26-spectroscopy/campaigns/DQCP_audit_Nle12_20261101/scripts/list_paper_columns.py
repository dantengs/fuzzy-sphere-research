# 列出数据副本里带论文派生列的表（只读列名，不读取数值），供后续盲分析排除。并核对 N10 g 的来源。
import csv, glob, os, re, collections
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAT = re.compile(r'(?i)(paper|literature|published|table_?(iii|vi)|^fuzzy(_error)?$|^qmc)')
man = {r['copy_path'].replace('\\', '/'): r for r in csv.DictReader(open(A + '/catalog/file_manifest.csv', encoding='utf-8-sig'))}
rows = []; n = 0
for dp, _, fs in os.walk(A + '/data'):
    for f in fs:
        if not f.lower().endswith(('.csv', '.tsv')): continue
        p = os.path.join(dp, f); n += 1
        try: h = open(p, encoding='utf-8-sig', errors='replace').readline()
        except OSError: continue
        b = [c.strip() for c in re.split(r'[,\t]', h) if PAT.search(c.strip())]
        if b:
            rel = os.path.relpath(p, A + '/data').replace('\\', '/')
            m = man.get(rel, {})
            rows.append((rel, m.get('family', ''), m.get('version', ''), ';'.join(b[:8]), str(m.get('original_paths', ''))[:220]))
with open(A + '/catalog/raw_tables_with_paper_columns.csv', 'w', encoding='utf-8-sig', newline='') as g:
    w = csv.writer(g); w.writerow(['copy_path', 'family', 'version', 'suspect_columns', 'original_paths']); w.writerows(rows)
print('tables scanned', n, 'with paper-derived columns', len(rows))
print('outside raw/:', [r[0] for r in rows if '/raw/' not in r[0]][:10])
print(collections.Counter(r[1] or '?' for r in rows).most_common())
print('explicit unblind-style names:', sorted(set(os.path.basename(r[0]).split('__')[-1] for r in rows if re.match(r'.*__(U\d_|.*vs_paper)', r[0])))[:12])
for f in glob.glob(A + '/data/N10/raw/**/*', recursive=True):
    pass
# N10 g 来源：只看定标记录中的取值与起点
for pat in ('selected_g*', 'tune*.toml', 'approved_gstar*', '*scan*.csv'):
    for p in glob.glob(A + f'/data/N10/raw/*hiscalar*/**/{pat}', recursive=True)[:3]:
        print('N10 tune file', p[-90:])
