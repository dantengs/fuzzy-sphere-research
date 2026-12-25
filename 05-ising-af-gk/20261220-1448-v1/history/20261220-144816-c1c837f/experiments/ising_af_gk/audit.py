"""Custodian-only pure comparison. Inputs are locked, decoded JSON objects."""
from math import hypot, isfinite
from model import LABELS


def compare(predictions, reference):
    if len(predictions) != 4:
        raise ValueError
    rows = []
    for i, (label, count) in enumerate(zip(LABELS, (2, 1, 1))):
        exact = reference[label]
        sectors = [p['sectors'][i] for p in predictions]
        for j in range(max(count, len(exact))):
            truth = exact[j] if j < len(exact) else None
            row = dict(label=label, index=j, ed=truth, grids=[], checks=[])
            rows.append(row)
            for s in sectors:
                if j >= len(s['energies']) or s['missing']:
                    row['grids'].append(None)
                    continue
                value = s['energies'][j]
                se = s.get('se', [None]*count)[j]
                row['grids'].append([value, se])
                if se is not None and truth is not None:
                    row['checks'].append(dict(
                        delta=value-truth, precision=0 < se <= .05,
                        repeat=s['chain_se'][j] <= 2*se,
                        bias=abs(s['bias'][j]) <= .5*se,
                        agreement=abs(value-truth) <= 4*se+.005))
            if len(row['checks']) == 4:
                changes = []
                for a, b in ((0, 1), (2, 3), (1, 3)):
                    x, u = row['grids'][a]
                    y, v = row['grids'][b]
                    changes.append(dict(pair=[a, b], delta=x-y,
                                        stable=abs(x-y) <= 4*hypot(u, v)+.005))
                row['changes'] = changes
                row['passed'] = (j < count and isfinite(truth) and
                    all(c['precision'] and c['repeat'] and c['bias'] and
                        c['agreement'] for c in row['checks']) and
                    all(c['stable'] for c in changes))
            else:
                row['passed'] = False
    passed = (set(reference) == set(LABELS) and
              all(r['passed'] for r in rows) and
              all('cov' in p and min(p['phase']) >= .2 for p in predictions))
    return dict(numerical_gate=passed, rows=rows, predictions=predictions,
                reference=reference)
