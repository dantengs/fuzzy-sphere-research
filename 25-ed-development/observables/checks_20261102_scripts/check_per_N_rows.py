"""Is per_N_rows.csv exactly every row of the production raw matrix files, with values copied verbatim?"""
import hashlib, math, os, sys
import numpy as np, pandas as pd

rel = sys.argv[1]                       # Nle10_corrected_release_20261019
f = os.path.join(rel, 'results', 'current', 'ope', 'per_N_rows.csv')
df = pd.read_csv(f, low_memory=False)
print('per_N_rows rows', len(df), 'sha', hashlib.sha256(open(f, 'rb').read()).hexdigest()[:16])
print('namespaces', df.namespace.value_counts().to_dict())
paper_cols = [c for c in df.columns if 'paper' in c.lower()]
print('paper-derived columns', paper_cols)

bad = 0
for src, g in df.groupby('source_file'):
    p = src if os.path.exists(src) else None
    if p is None:                        # release may have been built elsewhere; map to the local inputs tree
        tail = src.replace('\\', '/').split('/inputs/')[-1]
        p = os.path.join(rel, 'inputs', *tail.split('/'))
    raw = pd.read_csv(p, low_memory=False)
    ids = sorted(int(x.split(':row')[1]) for x in g.raw_row_id)
    full = ids == list(range(2, len(raw) + 2))
    # verbatim columns: every raw column present in per_N_rows must be identical row by row
    g = g.assign(_i=[int(x.split(':row')[1]) - 2 for x in g.raw_row_id]).sort_values('_i')
    diffcols = []; worst = 0.0
    for c in raw.columns:
        if c not in g.columns or c == 'N': continue
        a, b = raw[c].values, g[c].values
        try:
            a = a.astype(float); b = b.astype(float)
            if not np.array_equal(np.isnan(a), np.isnan(b)):
                diffcols.append(c + '(nan pattern)'); continue
            m = ~np.isnan(a)
            r = np.abs(a[m] - b[m]) / np.maximum(np.abs(a[m]), 1e-300)
            rmax = float(r.max()) if r.size else 0.0
            worst = max(worst, rmax)
            if rmax > 1e-15: diffcols.append(f'{c}({rmax:.1e})')
        except (ValueError, TypeError):
            if list(map(str, a)) != list(map(str, b)): diffcols.append(c)
    ok = full and not diffcols
    bad += not ok
    print(f"{'OK ' if ok else 'BAD'} N{int(g.N.iloc[0])} {g.namespace.iloc[0]:22s} raw_rows={len(raw):6d} in_table={len(g):6d} "
          f"all_rows={full} max_rel_diff={worst:.1e} "
          f"sha={hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]} {os.path.relpath(p, rel)}"
          + (f" DIFF={diffcols}" if diffcols else ''))

# derived columns blindpd reads: spin factor closed form, and lambda from me / Z / CG
i = df[df.normalization_status == 'ok'].copy()
l = i['rank'].astype(int)
spin = np.array([math.sqrt(math.prod(range(1, 2 * k + 2, 2)) / math.factorial(k)) for k in l])
print('spin_factor closed form max |diff|', float(np.nanmax(np.abs(i.spin_factor.values - spin))))
lam = spin * np.abs(i.me.astype(float)) / np.abs(i.normalization_Z.astype(float)) / i.cg_iso.astype(float)
print('lambda_iso_magnitude = c_l |me| / |Z| / CG  max rel diff',
      float(np.nanmax(np.abs(lam - i.lambda_iso_magnitude) / np.maximum(1e-300, np.abs(i.lambda_iso_magnitude)))))
print('files not reproduced verbatim/completely:', bad)
