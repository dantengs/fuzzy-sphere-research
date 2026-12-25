import hashlib, os, sys
rel, catalog = sys.argv[1], sys.argv[2]
cl = {}
for line in open(catalog, encoding='utf-8'):
    parts = line.strip().split(None, 1)
    if len(parts) == 2:
        cl[parts[1]] = parts[0]
ok = 0
for kind, cdir in (('fullQ', 'Tcc_XY_Missing_20261017/fullQ'), ('half', 'Tcc_XY_Missing_20261017/stageB/half')):
    for n in range(5, 11):
        p = os.path.join(rel, 'inputs', kind, f'N{n}', 'xy_blocks_raw.csv')
        h = hashlib.sha256(open(p, 'rb').read()).hexdigest()
        c = cl.get(f'{cdir}/N{n}/xy_blocks_raw.csv')
        ok += h == c
        print(f'{kind:5s} N{n:2d} local={h[:16]} cluster={(c or "MISSING")[:16]} {"same" if h == c else "DIFFERENT"}')
print('identical to cluster production:', ok, '/ 12')
