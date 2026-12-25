# 扫描本地 csv/tsv 表头，得到数据格式清单（只读，只取第一行）。
# 盲分析边界：路径或列名含 paper/unblind/tableVI 的文件只记路径，不读内容。
import csv, os, re, sys, collections, json
a = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = list(csv.DictReader(open(a + '/catalog/local_all_files.tsv', encoding='utf-8'), delimiter='\t'))
EXCL = re.compile(r'(?i)(^|[\\/])(o5[_-]|o5cc|O5 vector|ising_|o5-direct|\.julia|site-packages|python_packages|node_modules|figure_work|literature_tmp|review_skydive|__pycache__)')
BLIND = re.compile(r'(?i)(unblind|paper|tableVI|tablevi|table_vi|weight_gate_085)')
sig = collections.defaultdict(list); blinded = []; fail = 0
for r in rows:
    if r['ext'] not in ('.csv', '.tsv'): continue
    p = r['path']
    if EXCL.search(p): continue
    if BLIND.search(p):
        blinded.append(p); continue
    try:
        with open(p, encoding='utf-8', errors='replace') as f:
            line = f.readline().strip()
    except OSError:
        fail += 1; continue
    sep = '\t' if r['ext'] == '.tsv' else ','
    cols = tuple(c.strip() for c in line.split(sep))[:40]
    if any(BLIND.search(c) for c in cols):
        cols = tuple(c if not BLIND.search(c) else '<blinded>' for c in cols)
    sig[(os.path.basename(p), cols)].append(p)
out = sorted(sig.items(), key=lambda kv: -len(kv[1]))
with open(a + '/catalog/header_signatures.json', 'w', encoding='utf-8') as g:
    json.dump([{'name': k[0], 'cols': k[1], 'n': len(v), 'examples': v[:6]} for k, v in out], g, ensure_ascii=False, indent=0)
open(a + '/catalog/blinded_paths_not_read.txt', 'w', encoding='utf-8').write('\n'.join(blinded))
print('signatures', len(out), 'blinded', len(blinded), 'fail', fail)
SPEC = re.compile(r'(?i)^(energy|E|E_raw|eig|eigenvalue|delta|Delta|Delta_est)$')
for k, v in out:
    cols = k[1]
    if any(SPEC.match(c) for c in cols) or re.search(r'(?i)spectrum|k2|ope|three_point|phiphi|lambda|primar', k[0]):
        print(f"{len(v):5d} {k[0][:38]:38s} {','.join(cols)[:150]}  ::{v[0][14:110]}")
