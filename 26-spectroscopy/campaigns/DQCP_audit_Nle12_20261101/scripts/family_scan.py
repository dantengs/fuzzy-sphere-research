# 按代码家族列出结果文件名频次，判断旧代码产出了什么数据。
import csv, os, re, collections, sys
a = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = list(csv.DictReader(open(a + '/catalog/local_all_files.tsv', encoding='utf-8'), delimiter='\t'))
FAM = sys.argv[1:]
for fam in FAM:
    c = collections.Counter(); size = 0; Ns = collections.Counter(); ex = {}
    for r in rows:
        p = r['path'].replace('\\', '/')
        if fam not in p: continue
        if r['ext'] in ('.jl', '.py', '.md', '.txt', '.log', '.sh', '.out', '.err', '.png', '.pdf', '.gitignore', ''): continue
        tail = p.split(fam, 1)[1]
        if '/.julia' in tail: continue
        n = os.path.basename(p); c[n] += 1; size += int(r['size']); ex.setdefault(n, tail)
        for m in re.findall(r'(?:^|[/_-])(?:N|n|nm|norb)(\d{1,2})(?=[/_.-]|$)', tail): Ns[int(m)] += 1
    print('##', fam, f'{size/1e6:.0f}MB', 'N:', sorted(Ns.items()))
    print('  ', [(k, v) for k, v in c.most_common(28) if not re.match(r'(Project|Manifest|payload)', k)])
