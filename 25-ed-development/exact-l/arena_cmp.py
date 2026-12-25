import re
def parse(path):
    secs={}; cur=None
    for line in open(path,encoding='utf-8'):
        line=line.rstrip('\n')
        if line.startswith('=='):
            cur=line; secs[cur]=[]
        elif cur: secs[cur].append(line)
    return secs
a=parse(r'X:\research\fuzzy sphere计算优化\arena_check_baseline.txt')
b=parse(r'X:\research\fuzzy sphere计算优化\arena_check_arena.txt')
for key in a:
    same = a[key]==b[key]
    print(f"{key}  baseline==arena: {same}")
# within-version serial vs parallel
for name,secs in (('baseline',a),('arena',b)):
    for N in ('4','5'):
        s=secs[f'== N={N} parallel=false ==']; p=secs[f'== N={N} parallel=true ==']
        print(f"{name} N={N} serial==parallel: {s==p}")
