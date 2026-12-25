import json, re, os, collections, sys
a = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sig = json.load(open(a + '/catalog/header_signatures.json', encoding='utf-8'))
E = re.compile(r'(?i)^\W*(energy|e|e_raw|eig|eigenvalue|energy_raw|e_abs|energies|ground_energy)$')
fam = collections.defaultdict(list)
def family(p):
    p = p.replace('\\', '/')
    m = re.search(r'(CodeXFiles|worktrees)/(.*)', p)
    parts = m.group(2).split('/')
    return '/'.join(parts[:3])
for s in sig:
    if any(E.match(c) for c in s['cols']):
        for ex in s['examples'][:1]:
            fam[family(ex)].append((s['n'], s['name'], ','.join(s['cols'])[:110]))
for k in sorted(fam):
    print('##', k)
    for n, name, c in sorted(fam[k], reverse=True)[:6]:
        print(f'  {n:4d} {name[:34]:34s} {c}')
