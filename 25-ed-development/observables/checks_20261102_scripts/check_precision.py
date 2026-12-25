import os, sys
import numpy as np, pandas as pd
rel = sys.argv[1]
df = pd.read_csv(os.path.join(rel, 'results', 'current', 'ope', 'per_N_rows.csv'), low_memory=False, float_precision='round_trip')
tot = 0; worst = []
for src, g in df.groupby('source_file'):
    tail = src.replace('\\', '/').split('/inputs/')[-1]
    p = os.path.join(rel, 'inputs', *tail.split('/'))
    raw = pd.read_csv(p, low_memory=False, float_precision='round_trip')
    g = g.assign(_i=[int(x.split(':row')[1]) - 2 for x in g.raw_row_id]).sort_values('_i')
    for c in ('me_1', 'me_2', 'X_Delta', 'Z_Delta', 'X_K2', 'Z_K2', 'X_sigmaE', 'Z_sigmaE'):
        if c not in raw.columns: continue
        a = raw[c].values.astype(float); b = g[c].values.astype(float); m = ~np.isnan(a)
        d = np.abs(a[m] - b[m]); ne = int((a[m] != b[m]).sum()); tot += ne
        if ne:
            j = int(np.argmax(d)); worst.append((c, tail, ne, float(d[j]), float(a[m][j])))
print('values not bit-identical after round-trip parsing:', tot)
for w in sorted(worst, key=lambda x: -x[3])[:8]:
    print('  %-9s %-28s n=%d max|diff|=%.2e at value %.3e' % w)
# raw text vs table text for one file, to see the stored digits
p = os.path.join(rel, 'inputs', 'fullQ', 'N10', 'xy_blocks_raw.csv')
print(open(p, encoding='utf-8').readline().strip()[:200])
print(open(p, encoding='utf-8').readlines()[1].strip()[:300])
