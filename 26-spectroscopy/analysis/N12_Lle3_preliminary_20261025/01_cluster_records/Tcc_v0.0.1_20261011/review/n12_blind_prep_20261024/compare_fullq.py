"""Regression: compare a fullQ export with a reference export, column by column, on the given sectors.
usage: python3 compare_fullq.py NEW.csv REF.csv SECTOR[,SECTOR...]
Only edge_identity_sha may differ (it hashes the script file)."""
import csv, sys

new_path, ref_path, sectors = sys.argv[1], sys.argv[2], set(sys.argv[3].split(','))
SCRIPT_DEPENDENT = {'edge_identity_sha'}
KEY = ('N', 'sector', 'insertion', 'rank', 'X_label', 'Z_label')

def load(p):
    with open(p, newline='', encoding='utf-8') as f:
        rows = list(csv.DictReader(f))
    return {tuple(r[k] for k in KEY): r for r in rows if r['sector'] in sectors}

new, ref = load(new_path), load(ref_path)
assert ref, 'reference has no rows in the requested sectors'
assert set(new) == set(ref), f'row sets differ: only_new={len(set(new)-set(ref))} only_ref={len(set(ref)-set(new))}'
def close(a, b):
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    return abs(x - y) <= 1e-12 * max(1.0, abs(y))

diffs, nonbit, worst = {}, 0, 0.0
for k, r in ref.items():
    for col, v in r.items():
        if col in SCRIPT_DEPENDENT or new[k][col] == v:
            continue
        if close(new[k][col], v):
            nonbit += 1; worst = max(worst, abs(float(new[k][col]) - float(v)))
            continue
        diffs[col] = diffs.get(col, 0) + 1
assert not diffs, f'columns differ: {diffs}'
print(f'FULLQ_REGRESS_PASS rows={len(ref)} sectors={sorted(sectors)} non_bitwise_cells={nonbit} max_abs_diff={worst:.3e} '
      f'(ignored: {sorted(SCRIPT_DEPENDENT)})')
