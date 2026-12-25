"""Private MC-only summaries. No reference input or validation selection."""
from hashlib import sha256
import numpy as np
from cell import BLOCKS, CHAINS, GRID, LAYOUT, config

D = BLOCKS*CHAINS
ROWS = 1+D+CHAINS


def axes(n):
    labels, widths = LAYOUT[n]
    return [f'{s}/{i}' for s, width in zip(labels, widths) for i in range(width)]


def stats(x):
    if x.shape[0] != ROWS or not np.isfinite(x).all():
        raise ValueError('replicate layout')
    y = x[1:D+1]
    delta = y-y.mean(axis=0)
    cov = delta.T@delta*((D-1)/D)
    return dict(value=x[0], se=np.sqrt(cov.diagonal()), cov=cov,
                bias=(D-1)*(y.mean(axis=0)-x[0]),
                stream_se=x[-CHAINS:].std(axis=0, ddof=1)/np.sqrt(CHAINS))


def roots(p, labels):
    keys = [f'delete-{j}-{b}' for j in range(CHAINS) for b in range(BLOCKS)]
    keys += [f'stream-{j}' for j in range(CHAINS)]
    if p['axes'] != labels:
        raise ValueError('incomplete uncertainty support')
    cols = []
    for name in labels:
        label, ordinal = name.split('/')
        s = p['sectors'][label]
        cols.append([r['energies'][int(ordinal)] for r in
                     [s]+[s['replicates'][k] for k in keys]])
    return np.asarray(cols, float).T


def derive(xs, labels):
    """Keep available absolute energies even if a global ground cannot be assigned."""
    out = []
    grounds = []
    for x in xs:
        if x is None:
            out.append(dict(reason='incomplete roots, see cell ledger'))
            continue
        e = stats(x)
        out.append(dict(energy=e, reduced_energy=stats(x/9.5)))
        i = int(x[0].argmin())
        floor = np.maximum(1e-10, 4*(e['se']+e['se'][i]))
        if (np.all(x.argmin(axis=1) == i) and np.all((x == x.min(axis=1)[:, None]).sum(1) == 1)
                and np.all(np.delete(x[0]-x[0,i]-floor, i) > 0)):
            grounds.append(i)
    if len(grounds) != len(GRID) or len(set(grounds)) != 1:
        return out, None, 'ambiguous or changing ground'
    i = grounds[0]
    a = labels.index('L0-/0')
    gaps = [x-x[:, i:i+1] for x in xs]
    for row, g in zip(out, gaps):
        row.update(ground=labels[i], gap=stats(g), reduced_gap=stats(g/9.5))
    if labels[i] != 'L0+/0' or any(
            np.any(g[:, a] <= 0) or g[0,a] <= max(1e-10, 4*r['gap']['se'][a])
            for g, r in zip(gaps, out)):
        return out, None, 'anchor or ground unsupported'
    ratios = [g/g[:, a:a+1] for g in gaps]
    for row, x in zip(out, ratios):
        row['ratio'] = stats(x)
    return out, ratios, None


def summarize(x, predictions, issues, manifest):
    labels = axes(x['n'])
    xs = []
    for i, p in enumerate(predictions):
        try:
            values = roots(p, labels)
            stats(values)
            xs.append(values)
        except (ArithmeticError, KeyError, IndexError, TypeError, ValueError):
            issues.append(f'grid {i} unsupported')
            xs.append(None)
    rows, ratios, reason = derive(xs, labels)
    if reason:
        issues.append(reason)
    changes = {}
    for a, b in ((0,1), (2,3), (1,3)):
        for name in ('energy','gap','ratio'):
            if name not in rows[a] or name not in rows[b]:
                continue
            l, r = rows[a][name], rows[b][name]
            delta = l['value']-r['value']
            cov = l['cov']+r['cov']
            se = np.sqrt(cov.diagonal())
            changes[f'{a}-{b}/{name}'] = dict(delta=delta, cov=cov, se=se)
            if name == 'energy' and np.any(abs(delta) > 4*se+.005):
                issues.append(f'energy change {a}-{b}')
    arrays = {}
    if xs[-1] is not None:
        arrays['energy'] = xs[-1]
        if 'ground' in rows[-1]:
            i = labels.index(rows[-1]['ground'])
            arrays['gap'] = xs[-1]-xs[-1][:, i:i+1]
        if ratios is not None:
            arrays['ratio'] = ratios[-1]
    from transport import decode, encode
    return decode(encode(dict(cell=x, config=config(x), manifest=manifest, axes=labels,
                              issues=issues, grids=rows, changes=changes, primary=arrays,
                              predictions_sha256=sha256(encode(predictions)).hexdigest())))


def from_lock(key, attestation):
    """Call in the isolated cell snapshot after external custody verification."""
    from model import CELL
    from evidence import collect, recover, intact, require
    from audit import statistics
    lock = attestation['mc']
    require(lock['config'] == config(CELL))
    for flag in ('reviewed','independent','authorized','locks_verified','origins_verified',
                 'attempts_reconciled'):
        require(attestation[flag] is True)
    blocks, coverage = collect('mc', key, lock)
    pred = recover(blocks, coverage, lock)
    issues = []
    if not intact(coverage) or attestation.get('scheduler_success') is not True:
        issues.append('ineligible custody or attempt')
    for i, p in enumerate(pred):
        try:
            require(min(p['phase']) >= .2 and min(p['denominator']) > 0)
            var = np.diag(p['matrix_cov']).reshape(2,-1)
            require((var >= 0).all() and (np.sqrt(var) <= np.array([[.005],[.05]])).all())
            for label, width in zip(*LAYOUT[CELL['n']]):
                for j in range(width):
                    item = {}
                    statistics(p['sectors'][label], width, j, item)
                    require(item.get('precision') is True)
        except (KeyError, TypeError, ValueError):
            issues.append(f'grid {i} MC precision or support')
    return summarize(CELL, pred, issues, lock['manifest']), coverage
